"""Fast tests of the module logic. They need no external programs."""
import random

import pytest

from donorscout.common import DonorscoutError, Hit, merge, read_fasta, revcomp
from donorscout.blast import in_shared
from donorscout.guides import find_cut, find_targets, guide_sites
from donorscout.insertions import (call_loci, donor_junctions, find_insertions, off_targets, summarize, unmatched,
                                   unplaced)
from donorscout.report import conclude, page, table_html

TARGETS = [dict(target="target1", chrom="chr1", start="1000", end="5000")]
GUIDES = [dict(guide="g1", chrom="chr1", cut="2000", match="full")]


def hit(query, subject, qs, qe, ss, se, qlen=3000, slen=2000, pident=100.0, bits=None, mismatch=0):
    n = qe - qs + 1
    return Hit(query, subject, pident, n, mismatch, 0, qs, qe, ss, se, 0.0, bits or 2.0 * n, qlen, slen)


def call(donor, ref, shared=()):
    rows, flanks = find_insertions("s", donor, ref, ref, shared, GUIDES, TARGETS, 600)
    return rows, call_loci("s", rows, flanks, TARGETS)[0]


def test_insertion_on_one_contig():
    rows, locus = call([hit("c", "d", 1001, 2000, 1, 1000)],
                       [hit("c", "chr1", 1, 1000, 1001, 2000), hit("c", "chr1", 2001, 3000, 2501, 3500)])
    assert rows[0]["status"] == "at_target" and rows[0]["distance_to_cut"] == 0
    assert (locus["call"], locus["left_edge"], locus["right_edge"]) == ("both_edges", "2000", "2501")
    assert (locus["replaced_start"], locus["replaced_end"], locus["replaced_bp"]) == (2001, 2500, 500)
    assert (locus["donor_orientation"], locus["note"]) == ("+", "ok")


def test_same_insertion_from_a_reversed_contig():
    rows, locus = call([hit("c", "d", 1001, 2000, 1000, 1)],
                       [hit("c", "chr1", 1, 1000, 3500, 2501), hit("c", "chr1", 2001, 3000, 2000, 1001)])
    assert (locus["left_edge"], locus["right_edge"], locus["donor_orientation"]) == ("2000", "2501", "+")


def test_edges_on_two_contigs():
    """Like KV285: each contig ends inside the donor, and one of them is reversed."""
    rows, locus = call([hit("a", "d", 1, 900, 1001, 1900), hit("b", "d", 1, 80, 82, 3)],
                       [hit("a", "chr1", 1000, 3000, 2000, 1), hit("b", "chr1", 100, 900, 2501, 3301)])
    assert {r["note"] for r in rows} == {"one side only"}
    assert (locus["call"], locus["replaced_bp"], locus["donor_orientation"]) == ("both_edges", 500, "-")
    assert "different contigs" in locus["note"]


def test_no_loss_one_edge_several_edges_and_none():
    donor = [hit("c", "d", 1001, 2000, 1, 1000)]
    left, right = hit("c", "chr1", 1, 1000, 1001, 2000), hit("c", "chr1", 2001, 3000, 2001, 3000)
    _, locus = call(donor, [left, right])
    assert (locus["replaced_bp"], locus["replaced_start"]) == (0, "NA")
    assert call(donor, [left])[1]["call"] == "one_edge"
    other = [hit("e", "d", 1001, 2000, 1, 1000)], [hit("e", "chr1", 1, 1000, 1101, 2100)]
    assert call(donor + other[0], [left, right] + other[1])[1]["call"] == "several_edges"
    assert call([], [])[1]["call"] == "not_found"


def test_status():
    donor = [hit("c", "d", 1001, 2000, 1, 1000)]
    at, away = hit("c", "chr1", 1, 1000, 1001, 2000), hit("c", "chr2", 2001, 3000, 1, 1000)
    twin = hit("c", "chr3", 1, 1000, 1, 1000)
    assert call(donor, [])[0][0]["status"] == "unplaced"
    assert call(donor, [away])[0][0]["status"] == "elsewhere"
    assert call(donor, [at, away])[0][0]["status"] == "mixed"
    rows, locus = call(donor, [at, twin])
    assert rows[0]["status"] == "ambiguous" and "chr3:1-1000" in rows[0]["note"]
    assert locus["call"] == "not_found" and "ambiguous contigs left out: c" in locus["note"]


DONOR_HIT = [hit("c", "d", 1001, 2000, 1, 1000)]


def sort_out(ref, donor=None):
    """Return (off-target rows, unplaced rows, summary) for one contig."""
    rows, flanks = find_insertions("s", donor or DONOR_HIT, ref, ref, (), GUIDES, TARGETS, 600)
    off, lost = off_targets(rows, flanks, TARGETS), unplaced(rows, flanks)
    loci = call_loci("s", rows, flanks, TARGETS)
    return off, lost, {s["category"]: s for s in summarize("s", rows, flanks, TARGETS, loci, off, lost)}


def test_off_targets():
    at, away = hit("c", "chr1", 1, 1000, 1001, 2000), hit("c", "chr2", 2001, 3000, 1, 1000)
    far = hit("c", "chr2", 1, 1000, 8001, 9000)
    assert sort_out([at, hit("c", "chr1", 2001, 3000, 2501, 3500)])[0] == []    # at the target: not listed
    (one,) = sort_out([away])[0]
    assert (one["offtarget"], one["status"], one["chrom"], one["start"], one["end"]) == \
           ("offtarget1", "elsewhere", "chr2", 1, 1)
    (both,) = sort_out([far, away])[0]
    assert (both["chrom"], both["start"], both["end"]) == ("chr2", 1, 9000)
    (mixed,) = sort_out([at, away])[0]
    assert mixed["status"] == "mixed" and "rearrangement" in mixed["note"]
    (split,) = sort_out([hit("c", "chr3", 1, 1000, 1, 1000), away])[0]
    assert (split["chrom"], split["start"]) == ("NA", "NA") and "different chromosomes" in split["note"]


def test_unplaced_is_kept_out_of_the_off_targets():
    """An off-target needs donor sequence joined to reference sequence."""
    off, lost, summary = sort_out([])
    assert off == [] and [r["contig"] for r in lost] == ["c"]
    assert (summary["unplaced"]["insertions"], summary["unplaced"]["contigs"]) == (1, 1)
    assert summary["off_target"]["insertions"] == 0 and summary["on_target"]["insertions"] == 0


def test_summary_counts_each_group():
    at = [hit("c", "chr1", 1, 1000, 1001, 2000), hit("c", "chr1", 2001, 3000, 2501, 3500)]
    stray = [hit("e", "d", 1001, 2000, 1, 1000)], [hit("e", "chr2", 1, 1000, 1, 1000)]
    off, lost, summary = sort_out(at + stray[1], DONOR_HIT + stray[0])
    assert [r["contig"] for r in off] == ["e"] and lost == []
    assert (summary["on_target"]["insertions"], summary["on_target"]["contig_names"]) == (1, "c")
    assert (summary["off_target"]["insertions"], summary["off_target"]["locations"]) == (1, "chr2:1000-1000")
    assert summary["on_target"]["locations"] == "chr1:2000-2501"
    assert summary["unplaced"]["insertions"] == 0 and summary["unplaced"]["locations"] == "NA"


def test_donor_junctions():
    a = hit("c", "d", 1, 1000, 1001, 2000)
    assert donor_junctions([a]) == []
    assert donor_junctions([a, hit("c", "d", 1000, 1800, 5, 805)]) == ["head_to_tail:2000>5"]
    assert donor_junctions([hit("c", "d", 1, 1000, 1000, 1), hit("c", "d", 1001, 1800, 2000, 1201)]) == ["head_to_tail:1>2000"]
    assert donor_junctions([a, hit("c", "d", 1001, 1800, 2000, 1201)]) == ["inverted:2000>2000"]
    first = hit("c", "d", 1, 500, 1, 500)
    assert donor_junctions([first, hit("c", "d", 501, 900, 1201, 1600)]) == ["rearranged:500>1201"]
    assert donor_junctions([first, hit("c", "d", 505, 900, 503, 898)]) == []       # a small indel
    assert donor_junctions([first, hit("c", "d", 600, 900, 1201, 1502)]) == []     # not adjacent
    assert donor_junctions([a, hit("c", "d", 100, 200, 5, 105)]) == []             # inside the first


def test_unmatched():
    seq = "A" * 10 + "C" * 40 + "G" * 50
    hits = [hit("c", "d", 1, 10, 1, 10)], [hit("c", "chr1", 51, 100, 1, 50)]
    assert unmatched({"c": seq}, *hits, 30) == {"c:11-50": "C" * 40}
    assert unmatched({"c": seq}, *hits, 41) == {}
    assert unmatched({"c": seq}, hits[0], [], 30) == {"c:11-100": seq[10:]}


def test_shared_regions():
    regions = [dict(donor="d", start="100", end="200")]
    assert in_shared(hit("c", "d", 1, 50, 199, 150), regions)
    assert not in_shared(hit("c", "d", 1, 60, 150, 209), regions)
    assert merge([(5, 9), (1, 4), (20, 30)]) == [[1, 9], [20, 30]]


def test_cut_follows_the_pam():
    guide = "ATCTATCATACTTACATCAT"
    assert find_cut("TTTTT" + guide + "AGGTT", 6, 25, "+") == (22, "AGG", "+")
    assert find_cut("TTCCT" + guide + "ATATT", 6, 25, "-") == (8, "AGG", "-")
    assert find_cut("TTCCT" + guide + "ATATT", 6, 25, "+") == (8, "AGG", "-")      # listed as the other strand
    assert find_cut("TTTTT" + guide + "ATATT", 6, 25, "+") == (22, "ATA", "NA")


def test_guides_are_not_guessed(capsys):
    """Repeated, distant, partial and missing guides."""
    rng = random.Random(3)
    dna = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    guides = {"g1": dna(20), "g2": dna(20), "g3": dna(20)}
    ref = {"a": dna(5000) + guides["g1"] + dna(45000) + guides["g1"] + dna(5000),
           "b": dna(300) + revcomp(guides["g2"]) + dna(5000)}
    hits = [hit("g1", "a", 1, 20, 5001, 5020), hit("g1", "a", 1, 20, 50021, 50040),
            hit("g2", "b", 1, 20, 320, 301), hit("g3", "b", 1, 16, 1000, 1015)]
    sites = guide_sites(hits, guides, ref)
    targets = find_targets(sites, guides, ref, 1000, 20000)
    assert [(t["chrom"], t["start"], t["end"]) for t in targets] == [("a", 4001, 6020), ("a", 49021, 51040), ("b", 1, 1320)]
    assert [t["note"].split(":")[0] for t in targets] == ["AMBIGUOUS", "AMBIGUOUS", "ok"]
    assert sites[-1]["match"] == "partial_16bp" and sites[-1]["target"] == "NA"
    err = capsys.readouterr().err
    assert "g3 has no perfect" in err and "g1 has 2 perfect" in err
    with pytest.raises(DonorscoutError):
        find_targets(sites[-1:], guides, ref, 1000, 20000)


def test_bad_fasta(tmp_path):
    f = tmp_path / "x.fa"
    f.write_text(">a\nAC\n>a\nGT\n")
    with pytest.raises(DonorscoutError):
        read_fasta(f)


def test_slurm_settings_are_optional(tmp_path):
    import yaml
    from donorscout import cli
    inputs = []
    for name in ("ref", "donor", "grna", "r1", "r2"):
        (tmp_path / name).write_text("x")
        inputs += [f"--{name}", str(tmp_path / name)]
    resources = lambda d: yaml.safe_load((tmp_path / d / "slurm/config.yaml").read_text())["default-resources"]
    cli.main(["init", str(tmp_path / "a"), *inputs, "--prefix", "s"])
    assert not {"slurm_partition", "slurm_account"} & set(resources("a"))
    cli.main(["init", str(tmp_path / "b"), *inputs, "--prefix", "s", "--partition", "p,q", "--account", "me"])
    assert (resources("b")["slurm_partition"], resources("b")["slurm_account"]) == ("p,q", "me")


def locus(**kw):
    row = dict(sample="s", target="target1", chrom="chr1", call="both_edges", left_edge="2000",
               right_edge="2501", replaced_start=2001, replaced_end=2500, replaced_bp=500,
               donor_orientation="+", contigs="c", note="ok")
    return dict(row, **kw)


def summary_rows(on=1, off=0, lost=0):
    counts = dict(on_target=on, off_target=off, unplaced=lost)
    return [dict(sample="s", category=k, insertions=v, contigs=v, locations="NA", contig_names="NA")
            for k, v in counts.items()]


def test_conclusion_states_what_was_found():
    head, points, flag = conclude("s", [locus()], summary_rows(), [], [], [])
    assert head == "s: donor insertion confirmed at 1 target of 1, both edges placed."
    assert "the donor replaced chr1:2,001-2,500 (500 bp of the reference is gone)" in points[0]
    assert "No off-target insertion" in points[1]
    assert not flag


def test_conclusion_flags_an_insertion_pieced_together():
    """Like KV297 and KV285: each edge comes from a different contig, so it is not spanned."""
    note = "edges are on different contigs, so the insertion is inferred, not spanned"
    head, points, flag = conclude("s", [locus(replaced_bp=-2, donor_orientation="-", note=note)],
                                  summary_rows(), [], [], [])
    assert head == "s: donor insertion found at 1 target of 1, both edges placed."
    assert "edges overlap by 2 bp" in points[0] and "reverse orientation" in points[0]
    assert "Confirm the junctions by PCR" in points[-1]
    assert flag


def test_conclusion_without_an_insertion():
    head, points, flag = conclude("s", [locus(call="not_found", left_edge="NA", right_edge="NA")],
                                  summary_rows(on=0), [], [], [])
    assert head == "s: no donor insertion found."
    assert "not proof" in points[0]
    assert not flag


def test_conclusion_reports_off_target_and_extra_copies():
    off = [dict(offtarget="offtarget1", contig="c2", chrom="chr2", start="7000", end="7100", note="ok")]
    lost = [dict(contig="c3", donor_junctions="head_to_tail:3627>6")]
    head, points, flag = conclude("s", [locus(call="not_found")], summary_rows(on=0, off=1, lost=1),
                                 off, lost, [])
    assert head == "s: the donor went into the genome away from every target."
    assert "Off-target insertion offtarget1 at chr2:7,000-7,100, on contig c2" in points[1]
    assert "1 donor insertion on 1 contig carry no genome sequence" in points[2]
    assert "head_to_tail:3627>6" in points[2] and flag


def test_page_is_self_contained_html_and_escapes_its_input():
    targets = [dict(target="target1", chrom="chr1", start="1", end="5000", guides="g1<&>")]
    tables = [("Targets", "One row per target.", [locus()])]
    text = page("s", [locus()], summary_rows(), [], [], [], targets, tables, "/nowhere", 1.0)
    assert text.startswith("<!DOCTYPE html>") and text.rstrip().endswith("</html>")
    assert "g1<&>" not in text and "g1&lt;&amp;&gt;" in text
    assert "<style>" in text and "<script" not in text      # no network and no code
    assert "No plots were made." in text


def test_table_html_keeps_every_row_and_column():
    rows = [dict(a="1", b="x"), dict(a="2", b="y")]
    assert table_html(rows).count("<tr>") == 3 and "<th>a</th><th>b</th>" in table_html(rows)
    assert table_html([]) == '<p class="note">None.</p>'
    many = [dict(a=str(i)) for i in range(5)]
    assert "2 further row(s) are in the TSV file." in table_html(many, limit=3)
