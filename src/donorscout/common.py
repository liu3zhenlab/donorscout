"""Helpers shared by the modules: running programs, BLAST hits, FASTA and tables."""
import os
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass

OUTFMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"


class DonorscoutError(Exception):
    """A problem to show to the user without a traceback."""


def program_env():
    """The environment for external programs.

    Programs installed beside this Python (the donorscout conda environment) come first on
    PATH, so they are found without activating it.
    """
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([os.path.dirname(sys.executable), env.get("PATH", "")])
    env.pop("PERL5LIB", None)       # may hold modules built for another perl
    return env


def run(cmd, capture=False, cwd=None):
    """Run a program, logging the command. Returns its output if capture is set."""
    cmd = [str(c) for c in cmd]
    print("+ " + shlex.join(cmd), file=sys.stderr, flush=True)
    env = program_env()
    path = shutil.which(cmd[0], path=env["PATH"])
    if not path:
        raise DonorscoutError(f"{cmd[0]} not found; `donorscout check` lists the programs needed")
    r = subprocess.run([path, *cmd[1:]], env=env, cwd=cwd, text=True, stdout=subprocess.PIPE if capture else None)
    if r.returncode:
        raise DonorscoutError(f"{cmd[0]} failed with exit code {r.returncode}")
    return r.stdout


@dataclass(frozen=True)
class Hit:
    """One BLAST alignment. Positions are 1-based and inclusive."""
    query: str
    subject: str
    pident: float
    length: int
    mismatch: int
    gapopen: int
    qs: int
    qe: int
    ss: int
    se: int
    evalue: float
    bits: float
    qlen: int
    slen: int
    raw: str = ""

    @classmethod
    def parse(cls, line):
        line = line.rstrip("\n")
        f = line.split("\t")
        return cls(f[0], f[1], float(f[2]), *map(int, f[3:10]), float(f[10]), float(f[11]),
                   int(f[12]), int(f[13]), line)

    @property
    def lo(self):
        return min(self.ss, self.se)

    @property
    def hi(self):
        return max(self.ss, self.se)

    @property
    def strand(self):
        return "+" if self.ss <= self.se else "-"

    def passes(self, identity, length):
        """Above both thresholds (not equal to them)."""
        return self.pident > identity and self.length > length


def blastn(query, db, threads=1, *options):
    out = run(["blastn", "-query", query, "-db", db, "-outfmt", OUTFMT, "-num_threads", threads, *options],
              capture=True)
    return [Hit.parse(line) for line in out.splitlines()]


def read_hits(path):
    with open(path) as fh:
        return [Hit.parse(line) for line in fh if line.strip()]


def write_hits(path, hits):
    with open(path, "w") as out:
        out.writelines(h.raw + "\n" for h in hits)


def read_fasta(path):
    """Return {name: sequence}; the name is the header up to the first space."""
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = (line[1:].split() or [""])[0]
                if not name or name in seqs:
                    raise DonorscoutError(f"empty or repeated sequence name '{name}' in {path}")
                seqs[name] = []
            elif line:
                if name is None:
                    raise DonorscoutError(f"{path} is not FASTA")
                seqs[name].append(line)
    return {n: "".join(parts) for n, parts in seqs.items()}


def write_fasta(path, seqs):
    with open(path, "w") as out:
        out.writelines(f">{n}\n{s}\n" for n, s in seqs.items())


def read_tsv(path):
    """Read a table with a header into a list of dicts."""
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def write_tsv(path, columns, rows):
    with open(path, "w") as out:
        out.write("\t".join(columns) + "\n")
        for row in rows:
            out.write("\t".join(str(row[c]) for c in columns) + "\n")


def merge(intervals, gap=0):
    """Merge 1-based inclusive intervals that overlap or lie within gap bp."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + gap + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))
