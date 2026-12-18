#!/usr/bin/env python3
"""
Step 2 of the Phase 5 pipeline.

Take an ALIGNED protein FASTA, compute per-column conservation, then write one
ChimeraX attribute file per reference strain -- each using that strain's OWN
residue numbering.

That last part is the whole point. Alignment column 400 is not residue 400 in
any given strain, and it is not the same residue number in two strains that
differ by an indel. Mapping back per-reference is what stops the RV-C
one-residue offset from silently shifting your colours.

Conservation = 1 - H / log2(20), where H is Shannon entropy over the amino
acids observed in that column (gaps excluded). 1.0 = invariant, 0.0 = maximally
variable. Note the log2(20) divisor: the log2(4) you used for nucleotides in
Phase 2 would give negative values here.

Usage:
  python3 conservation_defattr.py \
      --alignment 3D_all107_aln.faa \
      --reference RV-A=LC699419.1 \
      --reference RV-B=KF958309.1 \
      --reference RV-C=JF317015.1 \
      --prefix 3D --chain A
"""
import argparse
import math
import sys
from collections import Counter

from Bio import SeqIO

GAPS = set("-.")
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
MAX_H = math.log2(20)


def column_conservation(column):
    """Shannon-entropy conservation for one alignment column, gaps excluded."""
    residues = [c for c in column if c in AA20]
    gap_frac = 1.0 - len(residues) / len(column)
    if not residues:
        return None, gap_frac
    counts = Counter(residues)
    n = len(residues)
    h = -sum((c / n) * math.log2(c / n) for c in counts.values())
    return 1.0 - h / MAX_H, gap_frac


def column_to_resnum(aligned_seq):
    """0-based alignment column -> 1-based residue number in that sequence."""
    mapping = {}
    pos = 0
    for col, ch in enumerate(aligned_seq):
        if ch not in GAPS:
            pos += 1
            mapping[col] = pos
    return mapping


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", required=True, help="aligned protein FASTA")
    ap.add_argument("--reference", action="append", required=True, metavar="LABEL=SEQID",
                    help="repeatable, e.g. --reference RV-A=LC699419.1")
    ap.add_argument("--prefix", required=True, help="output filename prefix, e.g. 3D")
    ap.add_argument("--chain", default="A", help="chain ID in the structure (default A)")
    ap.add_argument("--max-gap", type=float, default=0.5,
                    help="skip columns with more than this gap fraction (default 0.5)")
    args = ap.parse_args()

    records = list(SeqIO.parse(args.alignment, "fasta"))
    if not records:
        sys.exit(f"No sequences in {args.alignment}")
    width = len(records[0].seq)
    if any(len(r.seq) != width for r in records):
        sys.exit("Sequences are not all the same length -- is this really an alignment?")

    print(f"{len(records)} sequences, {width} alignment columns")

    cons, gapfrac = [], []
    for i in range(width):
        c, g = column_conservation([str(r.seq)[i] for r in records])
        cons.append(c)
        gapfrac.append(g)

    scored = [c for c in cons if c is not None]
    print(f"mean conservation {sum(scored)/len(scored):.3f} over {len(scored)} scored columns")

    refs = {}
    for spec in args.reference:
        if "=" not in spec:
            sys.exit(f"--reference needs LABEL=SEQID, got {spec!r}")
        label, seqid = spec.split("=", 1)
        rec = next((r for r in records if seqid in r.id or seqid in r.description), None)
        if rec is None:
            sys.exit(f"Reference {seqid!r} not in the alignment. It must be included "
                     f"so its residue numbering can be recovered.")
        refs[label] = rec

    # Per-reference ChimeraX attribute files
    for label, rec in refs.items():
        c2r = column_to_resnum(str(rec.seq))
        path = f"{args.prefix}_{label.replace('-', '').lower()}.defattr"
        written = 0
        with open(path, "w") as fh:
            fh.write("attribute: conservation\n")
            fh.write("match mode: 1-to-1\n")
            fh.write("recipient: residues\n")
            for col in range(width):
                if col not in c2r:          # reference has a gap here
                    continue
                if cons[col] is None or gapfrac[col] > args.max_gap:
                    continue
                fh.write(f"\t/{args.chain}:{c2r[col]}\t{cons[col]:.4f}\n")
                written += 1
        print(f"  {path}: {written} residues scored (of {len(c2r)} in {label})")

    # One combined table for the report and for sanity checking
    table = f"{args.prefix}_conservation.tsv"
    labels = list(refs)
    maps = {l: column_to_resnum(str(r.seq)) for l, r in refs.items()}
    with open(table, "w") as fh:
        fh.write("column\tconservation\tgap_fraction\t" + "\t".join(labels) + "\n")
        for col in range(width):
            c = "" if cons[col] is None else f"{cons[col]:.4f}"
            nums = "\t".join(str(maps[l].get(col, "")) for l in labels)
            fh.write(f"{col+1}\t{c}\t{gapfrac[col]:.3f}\t{nums}\n")
    print(f"  {table}: full per-column table")

    # The check that catches offset bugs
    print("\nOffset check -- residue number at the same alignment column:")
    probe = [c for c in range(width) if all(c in maps[l] for l in labels)]
    for col in probe[:3] + probe[len(probe)//2:len(probe)//2+1] + probe[-3:]:
        nums = "  ".join(f"{l}:{maps[l][col]}" for l in labels)
        print(f"  column {col+1:4d} -> {nums}")
    print("If those numbers drift apart across the sequence, that is the indel showing up.\n"
          "That is expected and correct -- it is exactly what per-reference mapping fixes.")


if __name__ == "__main__":
    main()
