"""End-to-end tests on a made-up genome whose insertions are known. They need all programs."""
import gzip
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from donorscout import check, cli

MISSING = [name for name, _, _, problem in check.find_programs() if problem]
pytestmark = pytest.mark.skipif(bool(MISSING), reason=f"needs {', '.join(MISSING)}")
RC = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s[::-1].translate(RC)


def dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def reads(rng, genome, base, depth=40, n=150):
    with gzip.open(f"{base}_1.fq.gz", "wt", 1) as a, gzip.open(f"{base}_2.fq.gz", "wt", 1) as b:
        i = 0
        for seq in genome.values():
            for _ in range(len(seq) * depth // (2 * n)):
                size = int(rng.gauss(400, 30))
                s = rng.randrange(0, len(seq) - size)
                frag = seq[s:s + size]
                frag = rc(frag) if rng.random() < 0.5 else frag
                i += 1
                a.write(f"@r{i}/1\n{frag[:n]}\n+\n{'I' * n}\n")
                b.write(f"@r{i}/2\n{rc(frag)[:n]}\n+\n{'I' * n}\n")


def donorscout(*args, ok=True, env=None):
    r = subprocess.run([sys.executable, "-m", "donorscout", *map(str, args)], env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert (r.returncode == 0) == ok, r.stdout
    return r.stdout


def table(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """chrA has a plus-strand guide at 20001-20020 and a minus-strand guide at 22001-22020."""
    d = tmp_path_factory.mktemp("data")
    rng = random.Random(7)
    ref = {"chrA": dna(rng, 60000), "chrB": dna(rng, 40000)}
    a = ref["chrA"]                                          # NGG after g1, and after g2 on the other strand
    ref["chrA"] = a[:20020] + "AGG" + a[20023:21997] + "CCT" + a[22000:]
    promoter = ref["chrB"][30000:30300]                      # chrB:30001-30300
    donor = dna(rng, 700) + rc(promoter) + dna(rng, 1000)    # promoter at donor 701-1000
    (d / "ref.fa").write_text("".join(f">{k} test\n{v}\n" for k, v in ref.items()))
    (d / "donor.fa").write_text(f">donor\n{donor}\n")
    a = ref["chrA"]
    (d / "grna.fa").write_text(f">g1\n{a[20000:20020]}\n>g2\n{rc(a[22000:22020])}\n")
    # g1 cuts after 20017, g2 cuts after 22003: the piece between is replaced by the donor
    edited = {"chrA": a[:20017] + donor + a[22003:], "chrB": ref["chrB"]}
    reads(rng, edited, d / "edited")
    # donor inserted after chrB:10000 instead, in reverse
    b = ref["chrB"]
    reads(rng, {"chrA": a, "chrB": b[:10000] + rc(donor) + b[10000:]}, d / "stray")
    reads(rng, ref, d / "wild")
    return d


def options(data, sample):
    return ["--ref", data / "ref.fa", "--donor", data / "donor.fa", "--grna", data / "grna.fa",
            "--r1", data / f"{sample}_1.fq.gz", "--r2", data / f"{sample}_2.fq.gz", "--prefix", sample,
            "--threads", 4, "--memory", 4]


@pytest.fixture(scope="module")
def edited(data, tmp_path_factory):
    out = tmp_path_factory.mktemp("run") / "edited"
    donorscout("run", out, "--cores", 4, *options(data, "edited"))
    return out


def breakpoints(rows):
    return [r[f"{s}_breakpoint"] for r in rows for s in ("left", "right") if r[f"{s}_breakpoint"] != "NA"]


def near(found, chrom, expected, tol=6):
    # a few bases can match both donor and reference, so a breakpoint may shift slightly
    assert len(found) >= len(expected), found
    assert all(f.split(":")[0] == chrom for f in found), found
    pos = [int(f.split(":")[1]) for f in found]
    assert all(any(abs(p - e) <= tol for e in expected) for p in pos), found
    assert all(any(abs(p - e) <= tol for p in pos) for e in expected), found


def test_target_insertion(edited):
    guides = {g["guide"]: g for g in table(edited / "04_grna/guide_sites.tsv")}
    assert (guides["g1"]["start"], guides["g1"]["strand"], guides["g1"]["cut"]) == ("20001", "+", "20017")
    assert (guides["g2"]["start"], guides["g2"]["strand"], guides["g2"]["cut"]) == ("22001", "-", "22003")
    (t,) = table(edited / "04_grna/targets.tsv")
    assert (t["chrom"], t["start"], t["end"]) == ("chrA", "19001", "23020")
    (region,) = table(edited / "03_blast/donor_shared_with_ref.tsv")
    assert abs(int(region["start"]) - 701) <= 3 and abs(int(region["end"]) - 1000) <= 3
    rows = table(edited / "05_summary/edited.donor_contigs.tsv")
    assert rows and {r["status"] for r in rows} == {"at_target"}
    near(breakpoints(rows), "chrA", [20017, 22004])
    counts = {r["category"]: int(r["insertions"]) for r in table(edited / "05_summary/edited.summary.tsv")}
    assert counts == {"on_target": len(rows), "off_target": 0, "unplaced": 0}
    (locus,) = table(edited / "05_summary/edited.loci.tsv")
    assert (locus["call"], locus["donor_orientation"], locus["note"]) == ("both_edges", "+", "ok")
    assert abs(int(locus["replaced_bp"]) - 1986) <= 6
    assert (edited / "06_plot/edited/edited.target1.pdf").stat().st_size > 3000
    assert not list((edited / "06_plot/edited").glob("*.zoom.pdf"))   # zoom_flank is 0 by default


def test_report_shows_the_conclusion_and_the_plot(edited):
    text = (edited / "07_report/edited.report.html").read_text()
    assert "donor insertion confirmed at 1 target of 1" in text
    assert "the donor replaced chrA:" in text and "No off-target insertion" in text
    assert text.count("<img src=\"data:image/png;base64,") == 1      # the plot travels with the page
    for ending in ("summary.tsv", "loci.tsv", "donor_contigs.tsv"):
        rows = table(edited / f"05_summary/edited.{ending}")
        assert all(str(r[c]) in text for r in rows for c in rows[0])


def test_zoom_plot_when_asked_for(edited, tmp_path):
    """Works on a copy, so that the shared run folder keeps its settings and its results."""
    out = tmp_path / "zoom"
    shutil.copytree(edited, out)
    cfg = out / "config.yaml"
    cfg.write_text(cfg.read_text().replace("zoom_flank: 0 ", "zoom_flank: 2000 "))
    donorscout("run", out, "--cores", 4)
    assert (out / "06_plot/edited/edited.target1.zoom.pdf").stat().st_size > 3000
    assert (out / "06_plot/edited/edited.target1.pdf").stat().st_size > 3000


def test_second_run_does_nothing(edited):
    assert "Nothing to be done" in donorscout("run", edited, "--cores", 4)


def test_one_setting_reruns_its_steps_only(edited):
    cfg = edited / "config.yaml"
    old = cfg.read_text()
    cfg.write_text(old.replace("flank: 1000 ", "flank: 1500 "))
    out = donorscout("run", edited, "--cores", 4, "--dry-run")
    cfg.write_text(old)
    assert "rule guides" in out or "localrule guides" in out
    for step in ("trim", "assemble", "contigs"):
        assert f"rule {step}:" not in out


def test_changed_code_reruns_its_steps_only(edited):
    """A new version of a module must not leave old results in place."""
    source = cli.PKG / "insertions.py"
    copy = edited.parent / "src"
    shutil.copytree(cli.PKG, copy / "donorscout")
    new = copy / "donorscout/insertions.py"
    env = dict(os.environ, PYTHONPATH=str(copy))
    new.write_text(source.read_text() + "\n# a comment\n")
    assert "Nothing to be done" in donorscout("run", edited, "--cores", 4, "--dry-run", env=env)
    new.write_text(source.read_text().replace("TIE = 0.95", "TIE = 0.96"))
    out = donorscout("run", edited, "--cores", 4, "--dry-run", env=env)
    assert "rule insertions:" in out and "rule plot:" in out
    for step in ("trim", "assemble", "contigs", "guides"):
        assert f"rule {step}:" not in out


def test_existing_folder_is_protected(edited, data):
    assert "already has" in donorscout("init", edited, *options(data, "edited"), ok=False)
    assert "Edit that file" in donorscout("run", edited, "--memory", 5, ok=False)


def test_three_samples_in_one_run(data, tmp_path):
    out = tmp_path / "r"
    donorscout("init", out, *options(data, "edited"))
    with open(out / "samples.tsv", "a") as sheet:
        for name in ("stray", "wild"):
            print(name, data / f"{name}_1.fq.gz", data / f"{name}_2.fq.gz", sep="\t", file=sheet)
    donorscout("run", out, "--cores", 4)
    calls = {n: table(out / f"05_summary/{n}.loci.tsv")[0]["call"] for n in ("edited", "stray", "wild")}
    assert calls == {"edited": "both_edges", "stray": "not_found", "wild": "not_found"}
    rows = table(out / "05_summary/stray.donor_contigs.tsv")
    assert rows and {r["status"] for r in rows} == {"elsewhere"}
    near(breakpoints(rows), "chrB", [10000, 10001])
    (off,) = table(out / "05_summary/stray.offtargets.tsv")
    assert off["chrom"] == "chrB" and abs(int(off["start"]) - 10000) <= 3
    assert table(out / "05_summary/stray.unplaced.tsv") == []
    counts = {r["category"]: int(r["insertions"]) for r in table(out / "05_summary/stray.summary.tsv")}
    assert counts == {"on_target": 0, "off_target": 1, "unplaced": 0}
    # the off-target site is plotted too, without guide RNA marks
    assert (out / "06_plot/stray/stray.offtarget1.pdf").stat().st_size > 3000
    assert not (out / "06_plot/stray/offtarget1/grna.bed").read_text()
    for name in ("edited", "wild"):
        assert table(out / f"05_summary/{name}.offtargets.tsv") == []
        assert not list((out / f"06_plot/{name}").glob("*offtarget*"))
    assert (out / "06_plot/stray/stray.target1.no_contigs.txt").exists()
    # the native promoter must not be reported as an insertion
    assert table(out / "05_summary/wild.donor_contigs.tsv") == []


def test_broken_input_then_resume(data, tmp_path):
    good = (data / "edited_2.fq.gz").read_bytes()
    r1, r2 = tmp_path / "x_1.fq.gz", tmp_path / "x_2.fq.gz"
    r1.write_bytes((data / "edited_1.fq.gz").read_bytes())
    r2.write_bytes(good[:len(good) // 2])
    opts = options(data, "edited")
    opts[opts.index("--r1") + 1], opts[opts.index("--r2") + 1] = r1, r2
    out = tmp_path / "r"
    donorscout("run", out, "--cores", 4, "--keep-going", *opts, ok=False)
    assert not list(out.glob("01_trim/*"))
    assert (out / "logs/trim.edited.log").read_text().strip()
    assert (out / "04_grna/targets.tsv").exists()
    r2.write_bytes(good)
    text = donorscout("run", out, "--cores", 4)
    assert "rule guides:" not in text and "rule db:" not in text
    assert {r["status"] for r in table(out / "05_summary/edited.donor_contigs.tsv")} == {"at_target"}


def test_bad_sample_sheet(data, tmp_path):
    opts = options(data, "edited")
    opts[opts.index("--r2") + 1] = opts[opts.index("--r1") + 1]
    assert "same file" in donorscout("run", tmp_path / "r", *opts, ok=False)
