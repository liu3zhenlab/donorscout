"""Command line. `run` does everything; each step is also a command of its own."""
import argparse
import json
import os
import re
import subprocess
import sys
from importlib.resources import files
from pathlib import Path

import yaml

from donorscout import __version__, assemble, blast, check, guides, insertions, plot, trim
from donorscout.common import DonorscoutError

PKG = Path(str(files("donorscout")))
STEPS = [       # command, help, arguments, function
    ("check", "check that the external programs are there", check.add_arguments, check.main),
    ("trim", "trim reads with fastp", trim.add_arguments, trim.main),
    ("assemble", "assemble with SPAdes", assemble.add_arguments, assemble.main),
    ("db", "make a BLAST database", blast.add_db_arguments, blast.make_db),
    ("shared", "find donor parts that also occur in the reference", blast.add_shared_arguments, blast.shared),
    ("contigs", "find contigs with donor sequence and align them to the reference",
     blast.add_contigs_arguments, blast.contigs),
    ("guides", "map guide RNAs and define the target regions", guides.add_arguments, guides.main),
    ("insertions", "place the insertions and call each target", insertions.add_arguments, insertions.main),
    ("plot", "draw the homostack plots", plot.add_arguments, plot.main),
]
INPUTS = ("ref", "donor", "grna", "r1", "r2", "prefix")


def add_inputs(p):
    g = p.add_argument_group("inputs (needed to set up a new run folder)")
    g.add_argument("--ref", help="reference genome FASTA")
    g.add_argument("--donor", help="donor DNA FASTA, one sequence")
    g.add_argument("--grna", help="guide RNA FASTA, without the PAM")
    g.add_argument("--r1", help="read 1, fq.gz")
    g.add_argument("--r2", help="read 2, fq.gz")
    g.add_argument("--prefix", help="sample name, used in output file names")
    g = p.add_argument_group("settings written to a new run folder")
    g.add_argument("--threads", type=int, help="threads for the assembly (16)")
    g.add_argument("--memory", type=int, help="memory for the assembly, in GB (128)")
    g.add_argument("--spades-bin", help="folder holding spades.py, if it is not on PATH")
    g.add_argument("--homotools-dir", help="Homotools folder, holding homostack")
    g.add_argument("--plot-bin", help="folder holding MUMmer 4 and R, if they are not on PATH")
    g.add_argument("--partition", help="SLURM partition(s), comma-separated")
    g.add_argument("--account", help="SLURM account")


def settings(a):
    """Settings given on the command line, as {(section, key): value}."""
    full = lambda x: os.path.abspath(os.path.expanduser(x))
    s = {}
    for opt, key in (("ref", ("reference",)), ("donor", ("donor",)), ("grna", ("grna",)),
                     ("spades_bin", ("tools", "spades_bin")), ("homotools_dir", ("tools", "homotools_dir")),
                     ("plot_bin", ("tools", "plot_bin"))):
        if getattr(a, opt):
            s[key] = full(getattr(a, opt))
    if a.threads:
        s[("assemble", "threads")] = a.threads
    if a.memory:
        s[("assemble", "mem_mb")] = a.memory * 1024
    return s


def sample_line(a):
    return "\t".join([a.prefix, os.path.abspath(a.r1), os.path.abspath(a.r2)])


def init(a):
    out = Path(a.dir).resolve()
    if re.search(r"\s", str(out)):
        raise DonorscoutError("the run folder path must not contain spaces (homostack cannot handle them)")
    clash = [n for n in ("config.yaml", "samples.tsv", "slurm") if (out / n).exists()]
    if clash:
        raise DonorscoutError(f"{out} already has {', '.join(clash)}; nothing was changed")
    missing = [f"--{o}" for o in INPUTS if not getattr(a, o)]
    if missing:
        raise DonorscoutError(f"a new run folder needs {', '.join(missing)}")
    for o in INPUTS[:-1]:
        if not Path(getattr(a, o)).is_file():
            raise DonorscoutError(f"--{o}: file not found: {getattr(a, o)}")
    s = settings(a)
    values = {
        "REFERENCE": s[("reference",)], "DONOR": s[("donor",)], "GRNA": s[("grna",)],
        "SPADES_BIN": s.get(("tools", "spades_bin"), ""), "PLOT_BIN": s.get(("tools", "plot_bin"), ""),
        "HOMOTOOLS": s.get(("tools", "homotools_dir"), ""),
        "THREADS": s.get(("assemble", "threads"), 16), "MEM_MB": s.get(("assemble", "mem_mb"), 128 * 1024),
        "TRIM_THREADS": min(8, s.get(("assemble", "threads"), 16)),
    }
    text = (PKG / "template/config.yaml").read_text()
    text = re.sub(r"@([A-Z_]+)@", lambda m: json.dumps(values[m[1]]), text)
    profile = (PKG / "workflow/profiles/slurm/config.yaml").read_text()
    if a.partition:
        profile = profile.replace("CHANGE_partition", a.partition)
    if a.account:
        profile = profile.replace("CHANGE_account", a.account)
    (out / "slurm").mkdir(parents=True)
    (out / "config.yaml").write_text(text)
    (out / "samples.tsv").write_text((PKG / "template/samples.tsv").read_text() + sample_line(a) + "\n")
    (out / "slurm/config.yaml").write_text(profile)
    print(f"Created {out} (config.yaml, samples.tsv, slurm/config.yaml)")


def check_same(a, out):
    """An existing run folder keeps its settings; refuse options that disagree with it."""
    config = yaml.safe_load((out / "config.yaml").read_text())
    for key, value in settings(a).items():
        have = config
        for part in key:
            have = have[part]
        if have != value:
            raise DonorscoutError(f"{out}/config.yaml has {': '.join(key)}: {have}, not {value}. "
                     "Edit that file to change a setting.")
    if a.prefix or a.r1 or a.r2:
        if not (a.prefix and a.r1 and a.r2) or sample_line(a) not in (out / "samples.tsv").read_text().splitlines():
            raise DonorscoutError(f"--prefix, --r1 and --r2 differ from {out}/samples.tsv. Edit that file to change samples.")
    profile = yaml.safe_load((out / "slurm/config.yaml").read_text())["default-resources"]
    for opt in ("partition", "account"):
        if getattr(a, opt) and profile[f"slurm_{opt}"] != getattr(a, opt):
            raise DonorscoutError(f"--{opt} differs from {out}/slurm/config.yaml. Edit that file to change it.")


def run(a, extra):
    out = Path(a.dir).resolve()
    if (out / "config.yaml").exists():
        check_same(a, out)
    else:
        init(a)
    if not a.dry_run:
        check.require(yaml.safe_load((out / "config.yaml").read_text())["tools"])
    cmd = [sys.executable, "-m", "snakemake", "--snakefile", str(PKG / "workflow/Snakefile"),
           "--directory", str(out), "--configfile", str(out / "config.yaml"),
           "--rerun-incomplete", "--printshellcmds", "--show-failed-logs"]
    if a.slurm:
        if "CHANGE_" in (out / "slurm/config.yaml").read_text():
            raise DonorscoutError(f"set slurm_partition and slurm_account in {out}/slurm/config.yaml first")
        cmd += ["--profile", str(out / "slurm")]
    else:
        cmd += ["--cores", str(a.cores)]
    if a.dry_run:
        cmd.append("--dry-run")
    return subprocess.call(cmd + extra)


def main(argv=None):
    p = argparse.ArgumentParser(prog="donorscout", description="Find CRISPR donor-DNA insertions from Illumina reads.")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)
    q = sub.add_parser("init", help="make a run folder", allow_abbrev=False)
    q.add_argument("dir", metavar="DIR", help="run (output) folder")
    add_inputs(q)
    q = sub.add_parser("run", help="run or resume a run folder", allow_abbrev=False,
                       epilog="Other options are passed on to Snakemake, for example --unlock.")
    q.add_argument("dir", metavar="DIR", help="run (output) folder; set up first if it is new")
    q.add_argument("--slurm", action="store_true", help="submit the steps as SLURM jobs")
    q.add_argument("--cores", type=int, default=os.cpu_count(), help="cores for a local run (all)")
    q.add_argument("--dry-run", "-n", action="store_true", help="show what would run")
    add_inputs(q)
    for name, text, arguments, _ in STEPS:
        arguments(sub.add_parser(name, help=text, description=text, allow_abbrev=False))
    a, extra = p.parse_known_args(argv)
    if extra and a.command != "run":
        p.error("unknown options: " + " ".join(extra))
    try:
        if a.command == "run":
            return run(a, extra)
        if a.command == "init":
            return init(a)
        return next(f for name, _, _, f in STEPS if name == a.command)(a)
    except DonorscoutError as e:
        sys.exit(f"donorscout: ERROR: {e}")


if __name__ == "__main__":
    sys.exit(main())
