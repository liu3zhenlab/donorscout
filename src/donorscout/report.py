"""One HTML page per sample: what was found, the tables behind it, and the plots.

The page is self-contained, so it can be mailed or archived on its own. Plots are drawn
as PDF by the plot step and turned into images here; without a PDF renderer they are
linked instead, and the page then needs the plot folder beside it.
"""
import base64
import html
import io
import os
from pathlib import Path

from donorscout.common import read_tsv

TABLES = [      # file ending, heading, what the table says
    ("summary.tsv", "Summary", "How many insertions are on target, off target and unplaced."),
    ("loci.tsv", "Targets", "One row per target: the insertion call."),
    ("offtargets.tsv", "Off-target insertions", "Donor joined to the genome away from every target."),
    ("unplaced.tsv", "Unplaced donor contigs", "Donor sequence with no genome sequence beside it."),
    ("donor_contigs.tsv", "Donor insertions per contig", "The evidence each contig gives."),
]
CSS = """
:root { color-scheme: light dark; --line: #d7d7dc; --head: #f3f3f6; --ink: #1a1a1c; --bg: #fff;
        --muted: #5c5c66; --flag: #8a5a00; --flag-bg: #fff6e0; }
@media (prefers-color-scheme: dark) {
  :root { --line: #3a3a41; --head: #26262b; --ink: #ececf1; --bg: #161619;
          --muted: #a0a0ad; --flag: #f0c060; --flag-bg: #2c2410; }
}
* { box-sizing: border-box; }
body { margin: 0 auto; padding: 2.5rem 1.5rem 4rem; max-width: 70rem; background: var(--bg); color: var(--ink);
       font: 16px/1.6 system-ui, -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; }
h1 { font-size: 1.6rem; margin: 0 0 .25rem; }
h2 { font-size: 1.2rem; margin: 2.5rem 0 .5rem; padding-bottom: .3rem; border-bottom: 1px solid var(--line); }
h3 { font-size: 1rem; margin: 1.5rem 0 .4rem; }
p { margin: .5rem 0; }
.sub, .note { color: var(--muted); font-size: .875rem; }
.verdict { margin: 1.5rem 0; padding: 1rem 1.25rem; border: 1px solid var(--line); border-radius: 8px;
           background: var(--head); }
.verdict h2 { margin: 0 0 .5rem; border: 0; font-size: 1.25rem; }
.verdict ul { margin: .5rem 0 0; padding-left: 1.2rem; }
.verdict li { margin: .35rem 0; }
.flag { color: var(--flag); background: var(--flag-bg); border-color: var(--flag); }
.counts { display: flex; flex-wrap: wrap; gap: .75rem; margin: 1rem 0 0; padding: 0; list-style: none; }
.counts li { flex: 1 1 8rem; padding: .6rem .8rem; border: 1px solid var(--line); border-radius: 6px; }
.counts b { display: block; font-size: 1.5rem; line-height: 1.2; }
.scroll { overflow-x: auto; }
table { border-collapse: collapse; font-size: .8125rem; font-variant-numeric: tabular-nums; }
th, td { border: 1px solid var(--line); padding: .3rem .5rem; text-align: left; white-space: nowrap; }
th { background: var(--head); position: sticky; top: 0; }
td.wrap { white-space: normal; min-width: 14rem; }
figure { margin: 1.5rem 0; }
figure img { width: 100%; border: 1px solid var(--line); border-radius: 6px; background: #fff; }
figcaption { margin-top: .4rem; }
code { font-size: .9em; }
"""


def add_arguments(p):
    p.add_argument("--sample", required=True)
    p.add_argument("--summary", required=True, metavar="PREFIX",
                   help="PREFIX given to `donorscout insertions --out`")
    p.add_argument("--targets", required=True, help="targets.tsv")
    p.add_argument("--plots", required=True, metavar="DIR", help="plot folder for this sample")
    p.add_argument("--out", required=True, metavar="HTML")
    p.add_argument("--scale", type=float, default=3.0,
                   help="how finely the plot PDFs are turned into images (3.0)")


def count(summary):
    return {r["category"]: int(r["insertions"]) for r in summary}


def plural(n, one, many=None):
    return f"{n:,} {one if n == 1 else many or one + 's'}"


def describe_target(t):
    """What one row of the loci table means, in plain words."""
    where = f"{t['target']} ({t['chrom']})"
    if t["call"] == "both_edges":
        size = int(t["replaced_bp"])
        if size > 0:
            what = (f"the donor replaced {t['chrom']}:{int(t['replaced_start']):,}-{int(t['replaced_end']):,}"
                    f" ({size:,} bp of the reference is gone)")
        elif size == 0:
            what = "the donor went in without removing any reference sequence"
        else:
            what = f"the edges overlap by {-size:,} bp, so a few bases are shared by donor and reference"
        text = f"Donor insertion found at {where}: {what}."
        if t["donor_orientation"] == "-":
            text += " The donor is in reverse orientation."
        elif t["donor_orientation"] == "mixed":
            text += " Donor pieces point both ways, so the insertion is rearranged."
    elif t["call"] == "one_edge":
        edge = t["left_edge"] if t["left_edge"] != "NA" else t["right_edge"]
        text = (f"Donor sequence found at {where}, but only one edge of the insertion"
                f" ({t['chrom']}:{edge}). The other side was not assembled, so the insertion"
                " is real but its extent is unknown.")
    elif t["call"] == "several_edges":
        text = (f"Donor sequence found at {where}, but the contigs disagree about where the"
                f" insertion starts and ends (left {t['left_edge']}, right {t['right_edge']})."
                " This fits a mixture of plants, or a rearranged insertion.")
    else:
        text = (f"No donor-containing contig was placed at {where}. This is evidence against an"
                " insertion there, but not proof: a missing assembly gives the same result.")
    if t["note"] != "ok":
        text += f" ({t['note']})"
    return text


def conclude(sample, loci, summary, off, lost, contigs):
    """The headline and the points behind it. Returns (headline, [point], worth_a_look)."""
    n = count(summary)
    calls = [t["call"] for t in loci]
    found = [t for t in loci if t["call"] != "not_found"]
    spanned = any("different contigs" not in t["note"] for t in loci if t["call"] == "both_edges")
    if "both_edges" in calls:
        both = plural(calls.count("both_edges"), "target")
        word = "confirmed" if spanned else "found"
        headline = f"{sample}: donor insertion {word} at {both} of {len(loci)}, both edges placed."
    elif found:
        headline = f"{sample}: donor sequence sits at a target, but the insertion is not fully resolved."
    elif n.get("off_target"):
        headline = f"{sample}: the donor went into the genome away from every target."
    elif n.get("unplaced"):
        headline = f"{sample}: donor sequence is present, but none of it could be placed in the genome."
    else:
        headline = f"{sample}: no donor insertion found."
    points = [describe_target(t) for t in loci]
    if n.get("off_target"):
        for r in off:
            where = (f"{r['chrom']}:{int(r['start']):,}-{int(r['end']):,}" if r["chrom"] != "NA"
                     else "two different chromosomes")
            points.append(f"Off-target insertion {r['offtarget']} at {where}, on contig {r['contig']}."
                          + (f" ({r['note']})" if r["note"] != "ok" else ""))
    else:
        points.append("No off-target insertion was found: every donor junction to the genome is at a target.")
    if n.get("unplaced"):
        copies = [r for r in lost if r["donor_junctions"] != "none"]
        text = (f"{plural(n['unplaced'], 'donor insertion')} on"
                f" {plural(len({r['contig'] for r in lost}), 'contig')} carry no genome sequence,"
                " so they have no position.")
        if copies:
            text += (" Their donor sequence runs end to start ("
                     + ", ".join(sorted({r["donor_junctions"] for r in copies}))
                     + "), which fits extra donor copies in a row or a circular copy.")
        else:
            text += " These often mean extra donor copies elsewhere in the genome."
        points.append(text)
    look = [t["note"] for t in loci if t["call"] == "both_edges" and "different contigs" in t["note"]]
    if look and not spanned:
        points.append("No single contig spans the whole insertion, so each target call joins the edges of two"
                      " contigs. Confirm the junctions by PCR across each edge before relying on them.")
    if any(r["status"] == "ambiguous" for r in contigs):
        points.append("At least one contig flank fits several places in the genome equally well; those contigs"
                      " were left out of the target calls. See the note column.")
    worth = bool(look) or n.get("off_target") or any(r["status"] == "ambiguous" for r in contigs) \
        or any(c in ("several_edges", "one_edge") for c in calls)
    return headline, points, bool(worth)


def table_html(rows, limit=200):
    """A TSV as a table. Long text columns are allowed to wrap."""
    if not rows:
        return '<p class="note">None.</p>'
    columns = list(rows[0])
    wide = {"note", "contig_names", "contigs", "locations", "donor_junctions"}
    head = "".join(f"<th>{html.escape(c)}</th>" for c in columns)
    body = []
    for row in rows[:limit]:
        cells = "".join(f'<td{" class=wrap" if c in wide else ""}>{html.escape(str(row[c]))}</td>'
                        for c in columns)
        body.append(f"<tr>{cells}</tr>")
    more = (f'<p class="note">{len(rows) - limit} further row(s) are in the TSV file.</p>'
            if len(rows) > limit else "")
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>{more}'


def png(pdf, scale):
    """The first page of a PDF as PNG bytes, or None if no renderer is installed."""
    try:
        import pypdfium2
        from PIL import Image         # noqa: F401  (pypdfium2 needs it to make an image)
    except ImportError:
        return None
    with pypdfium2.PdfDocument(pdf) as doc:
        image = doc[0].render(scale=scale).to_pil()
    buffer = io.BytesIO()
    image.save(buffer, format="PNG", optimize=True)
    return buffer.getvalue()


def figures(sample, plots, scale, out=None):
    """Every plot made for this sample, as HTML, in the order targets then off-targets."""
    plots = Path(plots)
    order = lambda p: (0 if ".target" in p.name else 1, ".zoom" in p.name, p.name)
    out_html = []
    for pdf in sorted(plots.glob(f"{sample}.*.pdf"), key=order):
        name = pdf.name[len(sample) + 1:-4]
        caption = f"<code>{html.escape(pdf.name)}</code>: reference target, contig and donor, stacked."
        data = png(pdf, scale)
        if data:
            src = "data:image/png;base64," + base64.b64encode(data).decode()
            out_html.append(f'<figure><img src="{src}" alt="homostack plot of {html.escape(name)}">'
                       f"<figcaption class=note>{caption}</figcaption></figure>")
        else:
            link = os.path.relpath(pdf, Path(out).parent) if out else pdf.name
            out_html.append(f'<figure><figcaption class=note><a href="{html.escape(str(link))}">'
                            f"{caption}</a> Install pypdfium2 to see it here.</figcaption></figure>")
    for txt in sorted(plots.glob(f"{sample}.*.no_contigs.txt")):
        out_html.append(f'<p class="note">{html.escape(txt.read_text().strip())}.</p>')
    return out_html or ['<p class="note">No plots were made.</p>']


def page(sample, loci, summary, off, lost, contigs, targets, tables, plots, scale, out=None):
    headline, points, worth = conclude(sample, loci, summary, off, lost, contigs)
    n = count(summary)
    counts = "".join(f"<li><b>{n.get(k, 0)}</b>{label}</li>" for k, label in
                     (("on_target", "on target"), ("off_target", "off target"), ("unplaced", "unplaced")))
    body = [f"<h1>donorscout: {html.escape(sample)}</h1>",
            f'<p class="sub">{plural(len(targets), "target region")} from '
            f'{", ".join(html.escape(t["guides"]) for t in targets)}.</p>',
            f'<div class="verdict{" flag" if worth else ""}"><h2>{html.escape(headline)}</h2><ul>'
            + "".join(f"<li>{html.escape(p)}</li>" for p in points)
            + f'</ul><ul class="counts">{counts}</ul></div>']
    body.append("<h2>Plots</h2>")
    body += figures(sample, plots, scale, out)
    body.append("<h2>Tables</h2>")
    for heading, what, rows in tables:
        body.append(f"<h3>{html.escape(heading)}</h3><p class=note>{html.escape(what)}</p>")
        body.append(table_html(rows))
    return ("<!DOCTYPE html>\n<html lang=en>\n<head>\n<meta charset=utf-8>\n"
            '<meta name=viewport content="width=device-width, initial-scale=1">\n'
            f"<title>donorscout: {html.escape(sample)}</title>\n<style>{CSS}</style>\n</head>\n<body>\n"
            + "\n".join(body) + "\n</body>\n</html>\n")


def main(a):
    rows = {ending: read_tsv(f"{a.summary}.{ending}") for ending, _, _ in TABLES}
    tables = [(heading, what, rows[ending]) for ending, heading, what in TABLES]
    found = [rows[e] for e in ("loci.tsv", "summary.tsv", "offtargets.tsv", "unplaced.tsv", "donor_contigs.tsv")]
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page(a.sample, *found, read_tsv(a.targets), tables, a.plots, a.scale, out))
    print(f"{out}: {conclude(a.sample, *found)[0]}")
