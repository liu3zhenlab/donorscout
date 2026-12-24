"""Map guide RNAs to the reference and define the target regions."""
import sys
from pathlib import Path

from donorscout.common import DonorscoutError, blastn, read_fasta, revcomp, write_hits, write_tsv

GUIDE_COLS = ["guide", "chrom", "start", "end", "strand", "cut", "pam", "pam_strand", "match", "target"]
TARGET_COLS = ["target", "chrom", "guide_start", "guide_end", "start", "end", "guides", "note"]


def add_arguments(p):
    p.add_argument("--grna", required=True, help="guide RNA FASTA, without the PAM")
    p.add_argument("--reference", required=True, help="reference FASTA")
    p.add_argument("--ref-db", required=True, help="reference BLAST database")
    p.add_argument("--outdir", required=True, help="gets grna2ref.blast.tsv, guide_sites.tsv and targets.tsv")
    p.add_argument("--flank", type=int, default=1000, help="bp added on each side of the guide sites (1000)")
    p.add_argument("--max-distance", type=int, default=20000,
                   help="guide sites closer than this form one target (20000)")


def warn(message):
    print("WARNING: " + message, file=sys.stderr)


def find_cut(chrom, lo, hi, strand):
    """Return (last base left of the SpCas9 cut, PAM, strand with the PAM) for a site at lo-hi.

    The cut is 3 bp from an NGG PAM. The given strand is tried first, then the other one,
    because guides are sometimes written as the opposite strand.
    """
    after = {"+": chrom[hi:hi + 3].upper(), "-": revcomp(chrom[max(0, lo - 4):lo - 1]).upper()}
    cuts = {"+": hi - 3, "-": lo + 2}
    for s in (strand, "-" if strand == "+" else "+"):
        if len(after[s]) == 3 and after[s].endswith("GG"):
            return cuts[s], after[s], s
    return cuts[strand], after[strand] or "NA", "NA"


def guide_sites(hits, guides, ref):
    """One row per hit. Only perfect full-length sites get a cut position."""
    rows = []
    for h in hits:
        full = h.length == len(guides[h.query]) and h.mismatch == 0 and h.gapopen == 0
        cut, pam, pam_strand = find_cut(ref[h.subject], h.lo, h.hi, h.strand) if full else ("NA",) * 3
        if full and pam_strand == "NA":
            warn(f"{h.query} at {h.subject}:{h.lo}-{h.hi}: no NGG next to the site, so the cut position is a guess")
        elif full and pam_strand != h.strand:
            warn(f"{h.query} at {h.subject}:{h.lo}-{h.hi}: the PAM ({pam}) follows the reverse complement, so the "
                 "guide file seems to hold the opposite strand; the cut is placed from the PAM")
        rows.append(dict(guide=h.query, chrom=h.subject, start=h.lo, end=h.hi, strand=h.strand, cut=cut, pam=pam,
                         pam_strand=pam_strand, match="full" if full else f"partial_{h.length}bp", target="NA"))
    return sorted(rows, key=lambda r: (r["guide"], r["match"], r["chrom"], r["start"]))


def find_targets(sites, guides, ref, flank, max_distance):
    """Group the perfect sites into targets; also fills in the target column of sites."""
    full = sorted((r for r in sites if r["match"] == "full"), key=lambda r: (r["chrom"], r["start"]))
    count = {g: sum(r["guide"] == g for r in full) for g in guides}
    for g, n in count.items():
        if n == 0:
            warn(f"{g} has no perfect full-length site in the reference")
        elif n > 1:
            warn(f"{g} has {n} perfect sites; the intended one is ambiguous")
    if not full:
        raise DonorscoutError("no guide has a perfect full-length site, so there is no target region. "
                              "Check that the guides exclude the PAM and match this reference.")
    clusters = []
    for r in full:
        last = clusters[-1][-1] if clusters else None
        if last and last["chrom"] == r["chrom"] and r["start"] - last["end"] <= max_distance:
            clusters[-1].append(r)
        else:
            clusters.append([r])
    if len(clusters) > 1:
        warn(f"guide sites form {len(clusters)} separate targets")
    targets = []
    for i, members in enumerate(clusters, 1):
        chrom, lo, hi = members[0]["chrom"], members[0]["start"], max(r["end"] for r in members)
        for r in members:
            r["target"] = f"target{i}"
        multi = sorted({r["guide"] for r in members if count[r["guide"]] > 1})
        targets.append(dict(target=f"target{i}", chrom=chrom, guide_start=lo, guide_end=hi,
                            start=max(1, lo - flank), end=min(len(ref[chrom]), hi + flank),
                            guides=",".join(sorted({r["guide"] for r in members})),
                            note="AMBIGUOUS:multi-site:" + ",".join(multi) if multi else "ok"))
    return targets


def main(a):
    guides, ref = read_fasta(a.grna), read_fasta(a.reference)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    hits = blastn(a.grna, a.ref_db, 1, "-word_size", 15)
    write_hits(out / "grna2ref.blast.tsv", hits)
    sites = guide_sites(hits, guides, ref)
    targets = find_targets(sites, guides, ref, a.flank, a.max_distance)
    write_tsv(out / "guide_sites.tsv", GUIDE_COLS, sites)
    write_tsv(out / "targets.tsv", TARGET_COLS, targets)
    for t in targets:
        print("{target}: {chrom}:{start}-{end} ({guides}) {note}".format(**t))
