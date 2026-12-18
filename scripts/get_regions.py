#!/usr/bin/env python3
"""
BIOL 469 - get gene boundaries (5' UTR, VP4..VP1, 2A..3D, 3' UTR) for a reference genome
that has no mat_peptide annotation, by transferring them from an annotated genome.

Run on a machine that can reach NCBI (e.g. genomics1).

  # 1) which of my representatives already have mat_peptide features?
  python3 get_regions.py check --email you@uwaterloo.ca --ids RVA_ids.txt

  # 2) make the regions table for sliding_window.py
  python3 get_regions.py transfer --email you@uwaterloo.ca \
        --target LC699419.1 --taxid 147711 --out RVA_regions.tsv
     (--taxid: RV-A 147711, RV-B 147712, RV-C 463676; the script searches NCBI RefSeq
      for an annotated genome of that species. Or give one yourself with --donor ACC.)

How the transfer works: both polyproteins are translated from their CDS and aligned
(global protein alignment, BLOSUM62). Each donor cleavage site is mapped to the matching
amino acid in the target, then converted back to nucleotide positions on the target.
"""
import argparse
import io
import re
import sys

from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

PEPTIDE_RE = re.compile(r"\b(VP[0-4]|[23][A-D])\b", re.I)


# ---------- NCBI -------------------------------------------------------------------
def fetch_gb(acc):
    with Entrez.efetch(db="nuccore", id=acc, rettype="gb", retmode="text") as h:
        return SeqIO.read(io.StringIO(h.read()), "genbank")


def fetch_many(accs):
    out = []
    for i in range(0, len(accs), 50):
        with Entrez.efetch(db="nuccore", id=",".join(accs[i:i + 50]), rettype="gb", retmode="text") as h:
            out += list(SeqIO.parse(io.StringIO(h.read()), "genbank"))
    return out


def find_refseq_donor(taxid):
    term = f"txid{taxid}[Organism:exp] AND refseq[filter] AND complete genome[title]"
    with Entrez.esearch(db="nuccore", term=term, retmax=20) as h:
        ids = Entrez.read(h)["IdList"]
    for rec in fetch_many(ids) if ids else []:
        if peptides(rec):
            return rec
    sys.exit(f"No annotated RefSeq genome found for taxid {taxid}; pass --donor ACCESSION")


# ---------- annotation helpers -----------------------------------------------------
def peptide_name(f):
    q = f.qualifiers
    m = PEPTIDE_RE.search(" ".join(q.get("product", []) + q.get("note", []) + q.get("gene", [])))
    return m.group(1).upper() if m else None


def peptides(rec):
    """[(name, start0, end0)] for named mat_peptides, sorted, skipping VP0 if VP4+VP2 exist."""
    peps = [(peptide_name(f), int(f.location.start), int(f.location.end))
            for f in rec.features if f.type == "mat_peptide"]
    peps = [p for p in peps if p[0]]
    names = {p[0] for p in peps}
    if {"VP4", "VP2"} <= names:
        peps = [p for p in peps if p[0] != "VP0"]
    return sorted(peps, key=lambda p: p[1])


def main_cds(rec):
    cds = [f for f in rec.features if f.type == "CDS"]
    if not cds:
        sys.exit(f"{rec.id}: no CDS feature")
    return max(cds, key=lambda f: len(f.location))


def polyprotein(rec, cds):
    tr = cds.qualifiers.get("translation")
    if tr:
        return tr[0]
    return str(cds.extract(rec.seq).translate(to_stop=True))


# ---------- commands ---------------------------------------------------------------
def cmd_check(a):
    accs = [l.split()[0] for l in open(a.ids) if l.strip()] if a.ids else []
    accs += a.acc or []
    accs = [x for tok in accs for x in re.split(r"[,\s]+", tok) if x]
    print("accession\tmat_peptides\tnames")
    hits = 0
    for rec in fetch_many(accs):
        p = peptides(rec)
        hits += bool(p)
        print(f"{rec.id}\t{len(p)}\t{','.join(n for n, *_ in p)}")
    print(f"\n{hits}/{len(accs)} records have named mat_peptide features", file=sys.stderr)


def transfer(donor, target):
    d_peps = peptides(donor)
    if not d_peps:
        sys.exit(f"donor {donor.id} has no mat_peptide features")
    d_cds, t_cds = main_cds(donor), main_cds(target)
    d_prot, t_prot = polyprotein(donor, d_cds), polyprotein(target, t_cds)
    d_start, t_start = int(d_cds.location.start), int(t_cds.location.start)

    al = PairwiseAligner(mode="global", open_gap_score=-10, extend_gap_score=-0.5,
                         substitution_matrix=substitution_matrices.load("BLOSUM62"))
    aln = al.align(d_prot, t_prot)[0]

    # donor aa index -> target aa index (nearest following aligned residue if gapped)
    d2t = {}
    for (ds, de), (ts, te) in zip(*aln.aligned):
        for k in range(de - ds):
            d2t[ds + k] = ts + k
    def map_aa(i, forward=True):
        step = 1 if forward else -1
        while i not in d2t and 0 <= i < len(d_prot):
            i += step
        return d2t.get(i)

    ident = sum(d_prot[ds + k] == t_prot[ts + k]
                for (ds, de), (ts, te) in zip(*aln.aligned) for k in range(de - ds))
    print(f"polyprotein identity donor vs target: {ident / max(len(d_prot), len(t_prot)):.1%} "
          f"({len(d_prot)} vs {len(t_prot)} aa)", file=sys.stderr)

    t_cds_end = int(t_cds.location.end)
    regions = [("5' UTR", 1, t_start)]
    for i, (name, s0, e0) in enumerate(d_peps):
        aa_s = map_aa((s0 - d_start) // 3, True)
        if i + 1 < len(d_peps):  # end = residue before next peptide's mapped start
            aa_next = map_aa((d_peps[i + 1][1] - d_start) // 3, True)
            nt_end = t_start + 3 * aa_next
        else:
            nt_end = t_cds_end
        regions.append((name, t_start + 3 * aa_s + 1, nt_end))
    regions.append(("3' UTR", t_cds_end + 1, len(target.seq)))
    return regions


def cmd_transfer(a):
    target = SeqIO.read(a.target_file, "genbank") if a.target_file else fetch_gb(a.target)
    if peptides(target):
        print(f"note: {target.id} already has mat_peptides - you can pass its .gb directly", file=sys.stderr)
    if a.donor_file:
        donor = SeqIO.read(a.donor_file, "genbank")
    elif a.donor:
        donor = fetch_gb(a.donor)
    elif a.taxid:
        donor = find_refseq_donor(a.taxid)
    else:
        sys.exit("give --donor, --donor-file or --taxid")
    print(f"donor: {donor.id} ({donor.description})", file=sys.stderr)
    regions = transfer(donor, target)
    with open(a.out, "w") as fh:
        fh.write(f"{target.id}\n# boundaries transferred from {donor.id} by polyprotein alignment\n")
        for name, s, e in regions:
            fh.write(f"{name}\t{s}\t{e}\n")
    for name, s, e in regions:
        print(f"{name:7s} {s:>5d}-{e:<5d} ({(e - s + 1)} nt)", file=sys.stderr)
    print(f"Saved {a.out}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="list which accessions have mat_peptide features")
    c.add_argument("--email", required=True)
    c.add_argument("--ids", help="file with one accession per line")
    c.add_argument("acc", nargs="*", help="accessions on the command line")
    t = sub.add_parser("transfer", help="write a regions .tsv for a target genome")
    t.add_argument("--email", default="none@example.com")
    t.add_argument("--target", help="target accession (your reference representative)")
    t.add_argument("--target-file", help="or a local GenBank file for the target")
    t.add_argument("--donor", help="annotated donor accession")
    t.add_argument("--donor-file", help="or a local GenBank file for the donor")
    t.add_argument("--taxid", help="search RefSeq for an annotated donor of this species")
    t.add_argument("--out", required=True)
    a = ap.parse_args()
    Entrez.email = a.email
    {"check": cmd_check, "transfer": cmd_transfer}[a.cmd](a)


if __name__ == "__main__":
    main()
