"""Draw homostack plots of reference target, contig and donor."""
import shutil
import sys
from pathlib import Path

from donorscout.common import DonorscoutError, read_fasta, read_tsv, run, write_fasta

HOMOSTACK = Path(__file__).resolve().parent / "homotools" / "homostack"     # a copy, see homotools/SOURCE


def add_arguments(p):
    p.add_argument("--sample", required=True)
    p.add_argument("--summary", required=True, help="donor_contigs.tsv made by `donorscout insertions`")
    p.add_argument("--contigs", required=True, help="FASTA with the donor-containing contigs")
    p.add_argument("--guides", required=True, help="guide_sites.tsv")
    p.add_argument("--targets", required=True, help="targets.tsv")
    p.add_argument("--offtargets", required=True, help="offtargets.tsv made by `donorscout insertions`")
    p.add_argument("--reference", required=True)
    p.add_argument("--donor", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--flank", type=int, default=1000,
                   help="reference bp drawn on each side of an off-target site (1000)")
    p.add_argument("--identity", type=int, default=90)
    p.add_argument("--match", type=int, default=50)
    p.add_argument("--zoom-flank", type=int, default=2000,
                   help="contig bp kept beside the donor in the extra zoomed plot; 0 for no such plot (2000)")


def main(a):
    ref, contigs = read_fasta(a.reference), read_fasta(a.contigs)
    donor, = read_fasta(a.donor).items()
    rows, guides = read_tsv(a.summary), read_tsv(a.guides)
    out = Path(a.outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    for t in read_tsv(a.targets):
        here = [r for r in rows if t["target"] in r["target"].split(",")]
        if not here:
            msg = f"{a.sample}: no donor-containing contig at {t['target']} ({t['chrom']}:{t['start']}-{t['end']})"
            print(f"WARNING: {msg}; nothing to plot", file=sys.stderr)
            (out / f"{a.sample}.{t['target']}.no_contigs.txt").write_text(msg + "\n")
            continue
        for zoom in dict.fromkeys((0, a.zoom_flank)):
            draw(a, t, here, guides, ref, contigs, donor, out, zoom)
    for r in read_tsv(a.offtargets):
        # an off-target site has no guide RNA to mark, so none is drawn
        if r["chrom"] == "NA":
            print(f"WARNING: {a.sample}: {r['offtarget']} has sides on two chromosomes; nothing to plot",
                  file=sys.stderr)
            continue
        region = dict(target=r["offtarget"], chrom=r["chrom"],
                      start=max(1, int(r["start"]) - a.flank),
                      end=min(len(ref[r["chrom"]]), int(r["end"]) + a.flank))
        for zoom in dict.fromkeys((0, a.zoom_flank)):
            draw(a, region, [r], [], ref, contigs, donor, out, zoom)


def window(rows, length, zoom):
    """0-based start and end of the contig part to draw."""
    if not zoom:
        return 0, length
    return (max(0, min(int(r["contig_start"]) for r in rows) - 1 - zoom),
            min(length, max(int(r["contig_end"]) for r in rows) + zoom))


def draw(a, t, here, guides, ref, contigs, donor, out, zoom):
    start, end = int(t["start"]), int(t["end"])     # 1-based, inclusive
    name = t["target"] + (".zoom" if zoom else "")
    work = out / name
    shutil.rmtree(work / "homostack", ignore_errors=True)
    work.mkdir(exist_ok=True)
    write_fasta(work / "target.fasta", {"target": ref[t["chrom"]][start - 1:end]})
    write_fasta(work / "donor.fasta", {"donor": donor[1]})
    marks = [g for g in guides if g["target"] == t["target"]]
    with open(work / "grna.bed", "w") as bed:       # 0-based start, relative to the target
        for g in marks:
            print("target", int(g["start"]) - start, int(g["end"]) - start + 1, g["guide"], 0.2, g["strand"],
                  "orange", sep="\t", file=bed)
    annot = "grna.bed" if marks else "none"
    cmd = ["perl", HOMOSTACK]
    for i, contig in enumerate(dict.fromkeys(r["contig"] for r in here), 1):
        seq, label = contigs[contig], "_".join(contig.split("_")[:2])
        lo, hi = window([r for r in here if r["contig"] == contig], len(seq), zoom)
        if zoom:
            label += f":{lo + 1}-{hi}"
        write_fasta(work / f"chimctg_{i}.fasta", {f"chimctg_{i}": seq[lo:hi]})
        for fasta, bed, title in (("target.fasta", annot, f"{t['chrom']}:{start}-{end}"),
                                  (f"chimctg_{i}.fasta", "none", label), ("donor.fasta", "none", donor[0])):
            cmd += ["--seq", fasta, "--annot", bed, "--plotname", title]
    run(cmd + ["--match", a.match, "--identity", a.identity, "--threads", 1, "--prefix", "homostack",
               "--title", a.sample], cwd=work)
    # homostack can fail and still return 0, so check what it made
    pdf = work / "homostack" / "homostack.3.alnstack.pdf"
    n = sum(max(0, len(f.read_text().splitlines()) - 1) for f in (work / "homostack").glob("homostack.2.nucmer.*.txt"))
    if not pdf.is_file() or b"%%EOF" not in pdf.read_bytes()[-64:] or n == 0:
        raise DonorscoutError("homostack made no usable plot; see the messages above and `donorscout check`")
    pdf.rename(out / f"{a.sample}.{name}.pdf")
    print(f"{a.sample}.{name}.pdf: {n} alignments")
