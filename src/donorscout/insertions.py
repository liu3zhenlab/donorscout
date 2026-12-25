"""Place donor insertions on the reference and call what happened at each target.

For each donor block on a contig, the nearest reference alignment on each side gives a
breakpoint: the reference base next to the donor sequence. Breakpoints of all contigs
at a target are then combined into its two genomic edges.
"""
from collections import defaultdict
from dataclasses import dataclass

from donorscout.common import merge, read_fasta, read_hits, read_tsv, write_fasta, write_tsv

COLS = ["sample", "contig", "contig_length", "insertion", "contig_start", "contig_end", "donor_start",
        "donor_end", "donor_strand", "donor_identity", "donor_specific_bp", "donor_junctions",
        "left_breakpoint", "left_strand", "left_flank_bp", "left_gap_bp", "right_breakpoint", "right_strand",
        "right_flank_bp", "right_gap_bp", "nearest_guide", "distance_to_cut", "target", "status", "note"]
LOCUS_COLS = ["sample", "target", "chrom", "call", "left_edge", "right_edge", "replaced_start", "replaced_end",
              "replaced_bp", "donor_orientation", "contigs", "note"]
OFFTARGET_COLS = ["sample", "offtarget", "contig", "contig_length", "insertion", "chrom", "start", "end",
                  "left_breakpoint", "right_breakpoint", "contig_start", "contig_end", "donor_start", "donor_end",
                  "donor_strand", "donor_specific_bp", "donor_junctions", "status", "note"]
UNPLACED_COLS = ["sample", "contig", "contig_length", "insertion", "contig_start", "contig_end", "donor_start",
                 "donor_end", "donor_strand", "donor_identity", "donor_specific_bp", "donor_junctions", "note"]
SUMMARY_COLS = ["sample", "category", "insertions", "contigs", "locations", "contig_names"]
REACH = 50      # alignments ending within this many bp of the closest one compete
TIE = 0.95      # a rival with this share of the best bit score makes a location ambiguous
SLACK = 20      # donor pieces that line up within this many bp are one stretch
NEAR_END = 100  # a donor junction this close to both donor ends joins two copies


def add_arguments(p):
    p.add_argument("--sample", required=True)
    p.add_argument("--blast", required=True, metavar="PREFIX", help="PREFIX given to `donorscout contigs --out`")
    p.add_argument("--shared", required=True, help="table made by `donorscout shared`")
    p.add_argument("--guides", required=True, help="guide_sites.tsv")
    p.add_argument("--targets", required=True, help="targets.tsv")
    p.add_argument("--out", required=True, metavar="PREFIX",
                   help="writes PREFIX.summary.tsv, PREFIX.loci.tsv, PREFIX.offtargets.tsv, "
                        "PREFIX.unplaced.tsv, PREFIX.donor_contigs.tsv and PREFIX.unmatched.fasta")
    p.add_argument("--merge-gap", type=int, default=600,
                   help="donor hits on a contig closer than this are one insertion (600)")
    p.add_argument("--min-unmatched", type=int, default=30,
                   help="shortest unexplained contig stretch to write out (30)")


@dataclass
class Flank:
    """Reference alignment beside a donor block."""
    side: str       # left or right on the contig
    chrom: str
    pos: int
    strand: str
    length: int
    gap: int        # contig bp between donor and alignment; negative if they overlap
    rivals: list

    @property
    def edge(self):
        """Which genomic edge of the insertion this is: the flank lies left or right of it."""
        return "left" if (self.side == "left") == (self.strand == "+") else "right"


def flank(hits, start, end, side):
    """Best reference alignment on one side of a donor block, and any equally good rivals."""
    if side == "left":
        hits = [h for h in hits if h.qs < start and h.qe < end]
        near = [h for h in hits if h.qe >= max(x.qe for x in hits) - REACH]
    else:
        hits = [h for h in hits if h.qe > end and h.qs > start]
        near = [h for h in hits if h.qs <= min(x.qs for x in hits) + REACH]
    if not near:
        return None
    best, *others = sorted(near, key=lambda h: -h.bits)
    return Flank(side, best.subject, best.se if side == "left" else best.ss, best.strand, best.length,
                 start - best.qe - 1 if side == "left" else best.qs - end - 1,
                 [h for h in others if h.bits >= TIE * best.bits])


def target_of(side, targets):
    return next((t["target"] for t in targets
                 if t["chrom"] == side.chrom and int(t["start"]) <= side.pos <= int(t["end"])), None)


def place(sides, targets):
    """Return (status, target) from the breakpoints that could be located."""
    if not sides:
        return "unplaced", "NA"
    found = [target_of(s, targets) for s in sides]
    names = sorted({f for f in found if f})
    if any(s.rivals for s in sides):
        return "ambiguous", ",".join(names) or "NA"
    if not names:
        return "elsewhere", "NA"
    if None in found or len(names) > 1:
        return "mixed", ",".join(names)
    return "at_target", names[0]


def donor_junctions(hits):
    """Places on a contig where the donor sequence jumps, such as between two copies.

    Each is 'kind:from>to' in donor positions, read along the contig. head_to_tail means
    the end of one copy meets the start of the next; it also fits a circular molecule.
    """
    hits = sorted(hits, key=lambda h: (h.qs, -h.qe))
    pieces = []
    for h in hits:
        if not pieces or h.qe > pieces[-1].qe:      # skip hits lying inside a longer one
            pieces.append(h)
    found = []
    for a, b in zip(pieces, pieces[1:]):
        step = b.qs - a.qe
        if step > SLACK:                            # other sequence between: not a direct junction
            continue
        if a.strand != b.strand:
            kind = "inverted"
        else:
            way = 1 if a.strand == "+" else -1
            if abs((b.ss - a.se) * way - step) <= SLACK:
                continue
            tail, head = (a.se, b.ss) if way == 1 else (b.ss, a.se)
            kind = "head_to_tail" if tail > a.slen - NEAR_END and head <= NEAR_END else "rearranged"
        found.append(f"{kind}:{a.se}>{b.ss}")
    return found


def overlap(h, start, end):
    return max(0, min(h.qe, end) - max(h.qs, start) + 1)


def describe(h):
    return f"{h.subject}:{h.lo}-{h.hi}"


def find_insertions(sample, donor_hits, ref_hits, ref_all, shared, guides, targets, merge_gap):
    """Return one row per donor block, and the flanks found for each row."""
    donor, ref, weak = defaultdict(list), defaultdict(list), defaultdict(list)
    for table, hits in ((donor, donor_hits), (ref, ref_hits), (weak, ref_all)):
        for h in hits:
            table[h.query].append(h)
    cuts = [g for g in guides if g["match"] == "full"]
    rows, flanks = [], []
    for contig in sorted(donor, key=lambda c: -donor[c][0].qlen):
        blocks = merge([(h.qs, h.qe) for h in donor[contig]], merge_gap)
        for i, (start, end) in enumerate(blocks, 1):
            inside = [h for h in donor[contig] if h.qs >= start and h.qe <= end]
            spans = merge([(h.lo, h.hi) for h in inside])
            shared_bp = sum(max(0, min(e, int(x["end"])) - max(s, int(x["start"])) + 1)
                            for s, e in spans for x in shared)
            strands = {h.strand for h in inside}
            # an alignment lying in the donor block (such as a shared promoter) is not a flank
            is_flank = lambda h: overlap(h, start, end) <= 0.5 * h.length
            outside = [h for h in ref[contig] if is_flank(h)]
            left, right = (flank(outside, start, end, s) for s in ("left", "right"))
            sides = [s for s in (left, right) if s]
            status, target = place(sides, targets)
            notes = []
            if status == "ambiguous":
                notes.append("equal hits: " + "; ".join(sorted({describe(r) for s in sides for r in s.rivals})))
            if len(sides) == 1:
                notes.append("one side only")
            if len(strands) > 1:
                notes.append("donor pieces in both orientations")
            short = [h for h in weak[contig] if is_flank(h)]
            if not sides and short:
                h = max(short, key=lambda h: h.bits)
                notes.append(f"best weak hit {describe(h)} ({h.length} bp, {h.pident}%)")
            near = [(abs(s.pos - int(g["cut"])), g["guide"]) for s in sides for g in cuts if g["chrom"] == s.chrom]
            distance, guide = min(near) if near else ("NA", "NA")
            total = sum(h.length for h in inside)
            row = dict(sample=sample, contig=contig, contig_length=inside[0].qlen, insertion=i,
                       contig_start=start, contig_end=end, donor_start=spans[0][0], donor_end=spans[-1][1],
                       donor_strand="/".join(sorted(strands)),
                       donor_identity=round(sum(h.pident * h.length for h in inside) / total, 2),
                       donor_specific_bp=sum(e - s + 1 for s, e in spans) - shared_bp,
                       donor_junctions=";".join(donor_junctions(inside)) or "none",
                       nearest_guide=guide, distance_to_cut=distance, target=target, status=status,
                       note="; ".join(notes) or "ok")
            for name, s in (("left", left), ("right", right)):
                row[f"{name}_breakpoint"] = f"{s.chrom}:{s.pos}" if s else "NA"
                row[f"{name}_strand"] = s.strand if s else "NA"
                row[f"{name}_flank_bp"] = s.length if s else "NA"
                row[f"{name}_gap_bp"] = s.gap if s else "NA"
            rows.append(row)
            flanks.append(sides)
    return rows, flanks


def call_loci(sample, rows, flanks, targets):
    """Combine the breakpoints of all contigs at each target into one row."""
    loci = []
    for t in targets:
        edges, turns, contigs, unsure = {"left": set(), "right": set()}, set(), [], []
        both = False
        for row, sides in zip(rows, flanks):
            here = [s for s in sides if target_of(s, [t])]
            if here and row["status"] == "ambiguous":
                unsure.append(row["contig"])
                continue
            for s in here:
                edges[s.edge].add(s.pos)
                turns.add("both" if "/" in row["donor_strand"] else "+" if s.strand == row["donor_strand"] else "-")
            if here:
                contigs.append(row["contig"])
            both |= {s.edge for s in here} == {"left", "right"}
        left, right = sorted(edges["left"]), sorted(edges["right"])
        notes, start, end, size = [], "NA", "NA", "NA"
        if not left and not right:
            call = "not_found"
        elif not left or not right:
            call = "one_edge"
        elif len(left) > 1 or len(right) > 1:
            call = "several_edges"
        else:
            call = "both_edges"
            size = right[0] - left[0] - 1
            if size > 0:
                start, end = left[0] + 1, right[0] - 1
            if not both:
                notes.append("edges are on different contigs, so the insertion is inferred, not spanned")
        if unsure:
            notes.append("ambiguous contigs left out: " + ",".join(unsure))
        if any(r["status"] == "unplaced" for r in rows):
            notes.append("other donor contigs are unplaced")
        loci.append(dict(sample=sample, target=t["target"], chrom=t["chrom"], call=call,
                         left_edge=",".join(map(str, left)) or "NA", right_edge=",".join(map(str, right)) or "NA",
                         replaced_start=start, replaced_end=end, replaced_bp=size,
                         donor_orientation=turns.pop() if len(turns) == 1 else "mixed" if turns else "NA",
                         contigs=",".join(dict.fromkeys(contigs)) or "NA", note="; ".join(notes) or "ok"))
    return loci


def off_targets(rows, flanks, targets):
    """Donor insertions joined to reference sequence outside every target region.

    A row needs both donor sequence and a located reference flank, so each one is a real
    junction with a position in the genome. Insertions whose contig holds donor sequence
    only have no position and are listed by unplaced() instead. chrom, start and end give
    the stretch the off-target breakpoints lie in, and are NA only when the two sides fall
    on different chromosomes.
    """
    out = []
    for i, (row, sides) in enumerate(zip(rows, flanks), 1):
        away = [s for s in sides if not target_of(s, targets)]
        if not away:
            continue
        chroms = {s.chrom for s in away}
        notes = [row["note"]] if row["note"] != "ok" else []
        if row["status"] == "mixed":
            notes.append("the other side is at a target, so this looks like a rearrangement")
        if len(chroms) > 1:
            notes.append("the two sides are on different chromosomes: " + ",".join(sorted(chroms)))
        new = dict(row, offtarget=f"offtarget{len(out) + 1}", note="; ".join(notes) or "ok")
        new["chrom"] = away[0].chrom if len(chroms) == 1 else "NA"
        new["start"] = min(s.pos for s in away) if len(chroms) == 1 else "NA"
        new["end"] = max(s.pos for s in away) if len(chroms) == 1 else "NA"
        out.append(new)
    return out


def unplaced(rows, flanks):
    """Donor insertions with no reference sequence beside them, so they have no position."""
    return [row for row, sides in zip(rows, flanks) if not sides]


def summarize(sample, rows, flanks, targets, loci, off, lost):
    """Counts of the insertions found, by where they sit.

    An insertion with one side at a target and the other elsewhere counts in both groups.
    """
    at = [row for row, sides in zip(rows, flanks) if any(target_of(s, targets) for s in sides)]
    here = ",".join(dict.fromkeys(f"{t['chrom']}:{t['left_edge']}-{t['right_edge']}"
                                  for t in loci if t["call"] != "not_found"))
    there = ",".join(dict.fromkeys(f"{r['chrom']}:{r['start']}-{r['end']}" for r in off if r["chrom"] != "NA"))
    groups = [("on_target", at, here), ("off_target", off, there), ("unplaced", lost, "")]
    return [dict(sample=sample, category=name, insertions=len(group),
                 contigs=len({r["contig"] for r in group}),
                 locations=where or "NA",
                 contig_names=",".join(dict.fromkeys(r["contig"] for r in group)) or "NA")
            for name, group, where in groups]


def unmatched(contigs, donor_hits, ref_hits, min_length):
    """Contig stretches that match neither the donor nor the reference."""
    found = {}
    for name, seq in contigs.items():
        end = 0
        spans = merge([(h.qs, h.qe) for h in [*donor_hits, *ref_hits] if h.query == name])
        for s, e in [*spans, [len(seq) + 1, len(seq) + 1]]:
            if s - end - 1 >= min_length:
                found[f"{name}:{end + 1}-{s - 1}"] = seq[end:s - 1]
            end = e
    return found


def main(a):
    donor, ref = read_hits(f"{a.blast}.b2donor"), read_hits(f"{a.blast}.b2donor.tophit2genome")
    targets = read_tsv(a.targets)
    rows, flanks = find_insertions(a.sample, donor, ref, read_hits(f"{a.blast}.b2donor.tophit2genome.all"),
                                   read_tsv(a.shared), read_tsv(a.guides), targets, a.merge_gap)
    loci = call_loci(a.sample, rows, flanks, targets)
    off, lost = off_targets(rows, flanks, targets), unplaced(rows, flanks)
    summary = summarize(a.sample, rows, flanks, targets, loci, off, lost)
    write_tsv(f"{a.out}.donor_contigs.tsv", COLS, rows)
    write_tsv(f"{a.out}.loci.tsv", LOCUS_COLS, loci)
    write_tsv(f"{a.out}.offtargets.tsv", OFFTARGET_COLS, off)
    write_tsv(f"{a.out}.unplaced.tsv", UNPLACED_COLS, lost)
    write_tsv(f"{a.out}.summary.tsv", SUMMARY_COLS, summary)
    write_fasta(f"{a.out}.unmatched.fasta",
                unmatched(read_fasta(f"{a.blast}.b2donor.tophit.fasta"), donor, ref, a.min_unmatched))
    print(f"{a.sample}: {len(rows)} donor insertion(s) on {len({r['contig'] for r in rows})} contig(s)")
    for t in loci:
        print("{target}: {call}, left edge {left_edge}, right edge {right_edge}; {note}".format(**t))
    for r in off:
        where = f"{r['chrom']}:{r['start']}-{r['end']}" if r["chrom"] != "NA" else "two chromosomes"
        print(f"{r['offtarget']}: {where} on {r['contig']} ({r['status']})")
    for s in summary:
        print("{category}: {insertions} insertion(s) on {contigs} contig(s)".format(**s))
