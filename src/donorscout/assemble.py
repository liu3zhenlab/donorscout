"""Assemble trimmed reads with SPAdes (--isolate)."""
import os
import shutil
from pathlib import Path

from donorscout.common import DonorscoutError, run


def add_arguments(p):
    p.add_argument("--r1", required=True, help="trimmed read 1")
    p.add_argument("--r2", required=True, help="trimmed read 2")
    p.add_argument("--out", required=True, metavar="FASTA", help="contigs")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--memory", type=int, default=128, help="memory available, in GB (128)")
    p.add_argument("--spades-bin", default="", help="folder holding spades.py, if it is not on PATH")


def main(a):
    if os.path.realpath(a.r1) == os.path.realpath(a.r2):
        raise DonorscoutError("--r1 and --r2 are the same file")
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # a fixed name, so what a killed run left behind is removed by the next one
    work = Path(f"{out}.spades_tmp")
    shutil.rmtree(work, ignore_errors=True)
    # a little under the allocation, so that SPAdes stops with a message
    # instead of being killed by the scheduler
    memory = max(1, int(a.memory * 0.95))
    try:
        run(["spades.py", "-t", a.threads, "-m", memory, "-1", a.r1, "-2", a.r2, "--isolate", "-o", work],
            bin_dir=a.spades_bin)
        contigs = work / "contigs.fasta"
        if not contigs.is_file() or not contigs.stat().st_size:
            raise DonorscoutError("SPAdes made no contigs")
    except DonorscoutError as e:
        # keep the logs, not the many GB of intermediate files
        for f in ("spades.log", "params.txt"):
            if (work / f).is_file():
                shutil.copy(work / f, f"{out}.failed.{f}")
        raise DonorscoutError(f"{e}; see {out}.failed.spades.log")
    else:
        shutil.move(contigs, out)
        for f in ("spades.log", "params.txt"):
            Path(f"{out}.failed.{f}").unlink(missing_ok=True)
    finally:
        shutil.rmtree(work, ignore_errors=True)
