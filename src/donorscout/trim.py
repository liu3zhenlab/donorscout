"""Trim paired-end reads with fastp (default filters)."""
import os
import shutil
from pathlib import Path

from donorscout.common import DonorscoutError, run


def add_arguments(p):
    p.add_argument("--r1", required=True, help="read 1, fq.gz")
    p.add_argument("--r2", required=True, help="read 2, fq.gz")
    p.add_argument("--out", required=True, metavar="PREFIX",
                   help="writes PREFIX_c1.fq.gz, PREFIX_c2.fq.gz, PREFIX.json and PREFIX.html")
    p.add_argument("--threads", type=int, default=4)


def main(a):
    if os.path.realpath(a.r1) == os.path.realpath(a.r2):
        raise DonorscoutError("--r1 and --r2 are the same file")
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # Results get their final names only when fastp has succeeded. The folder name is fixed,
    # so what a killed run left behind is removed by the next one.
    tmp = Path(f"{out}.trim_tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir()
    try:
        t = tmp / out.name
        run(["fastp", "-i", a.r1, "-I", a.r2, "-o", f"{t}_c1.fq.gz", "-O", f"{t}_c2.fq.gz",
             "--json", f"{t}.json", "--html", f"{t}.html", "--thread", a.threads])
        for end in ("_c1.fq.gz", "_c2.fq.gz", ".json", ".html"):
            os.replace(f"{t}{end}", f"{out}{end}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
