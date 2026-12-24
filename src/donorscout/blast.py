"""BLAST steps: databases, donor regions shared with the reference, donor-containing contigs."""
import sys
from pathlib import Path

from donorscout.common import blastn, merge, read_fasta, read_tsv, run, write_fasta, write_hits, write_tsv


def add_db_arguments(p):
    p.add_argument("--fasta", required=True)
    p.add_argument("--out", required=True, metavar="DB", help="database name (path without extension)")


def make_db(a):
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    run(["makeblastdb", "-in", a.fasta, "-dbtype", "nucl", "-out", a.out])


def add_shared_arguments(p):
    p.add_argument("--donor", required=True, help="donor FASTA")
    p.add_argument("--ref-db", required=True, help="reference BLAST database")
    p.add_argument("--out", required=True, metavar="TSV")
    p.add_argument("--min-identity", type=float, default=90)
    p.add_argument("--min-length", type=int, default=50)


def shared(a):
    """Donor parts that also occur in the reference, such as a native promoter."""
    hits = [h for h in blastn(a.donor, a.ref_db) if h.pident >= a.min_identity and h.length >= a.min_length]
    for h in hits:
        print(f"{h.query}:{h.qs}-{h.qe} = {h.subject}:{h.lo}-{h.hi} ({h.pident}%)", file=sys.stderr)
    rows = [dict(donor=d, start=s, end=e) for d in dict.fromkeys(h.query for h in hits)
            for s, e in merge([(h.qs, h.qe) for h in hits if h.query == d])]
    write_tsv(a.out, ["donor", "start", "end"], rows)


def add_contigs_arguments(p):
    p.add_argument("--contigs", required=True, help="assembly FASTA")
    p.add_argument("--donor-db", required=True)
    p.add_argument("--ref-db", required=True)
    p.add_argument("--shared", required=True, help="table made by `donorscout shared`")
    p.add_argument("--out", required=True, metavar="PREFIX", help="writes PREFIX.b2donor and PREFIX.b2donor.tophit*")
    p.add_argument("--donor-min-identity", type=float, default=99, help="hits must be above this (99)")
    p.add_argument("--donor-min-length", type=int, default=50, help="hits must be above this (50)")
    p.add_argument("--ref-min-identity", type=float, default=99, help="hits must be above this (99)")
    p.add_argument("--ref-min-length", type=int, default=500, help="hits must be above this (500)")
    p.add_argument("--threads", type=int, default=1)


def in_shared(hit, regions):
    """True if a donor hit lies wholly in a region shared with the reference."""
    return any(hit.subject == r["donor"] and int(r["start"]) <= hit.lo and hit.hi <= int(r["end"]) for r in regions)


def contigs(a):
    """Find contigs with donor sequence, and align those to the reference."""
    regions = read_tsv(a.shared)
    donor = [h for h in blastn(a.contigs, a.donor_db, a.threads)
             if h.passes(a.donor_min_identity, a.donor_min_length) and not in_shared(h, regions)]
    names = {h.query for h in donor}
    print(f"{len(names)} contigs have donor-specific hits", file=sys.stderr)
    fasta = f"{a.out}.b2donor.tophit.fasta"
    write_hits(f"{a.out}.b2donor", donor)
    write_fasta(fasta, {n: s for n, s in read_fasta(a.contigs).items() if n in names} if names else {})
    ref = blastn(fasta, a.ref_db, a.threads) if names else []
    write_hits(f"{a.out}.b2donor.tophit2genome.all", ref)
    write_hits(f"{a.out}.b2donor.tophit2genome", [h for h in ref if h.passes(a.ref_min_identity, a.ref_min_length)])
