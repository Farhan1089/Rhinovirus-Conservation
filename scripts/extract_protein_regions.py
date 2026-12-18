#!/usr/bin/env python3
"""
Step 1 of the Phase 5 pipeline.

Slice one protein-coding region out of a per-species NUCLEOTIDE alignment and
translate every strain, giving an unaligned protein FASTA ready for MAFFT.

Why slice the alignment rather than each raw genome: the alignment already
tells you where the reference's coordinates sit in every other strain, so you
don't need mat_peptide annotations on all 107 genomes -- only on the reference.

Usage:
  python3 extract_protein_regions.py \
      --alignment rvA_aln.fasta \
      --reference LC699419.1 \
      --name 3D --start 5882 --end 7261 \
      --out rvA_3D.faa

--start/--end are 1-based inclusive positions in the UNGAPPED reference
sequence, in the same coordinate system your transferred boundary table uses.
If your table is in polyprotein amino-acid coordinates, convert first:
    nt_start = cds_start + (aa_start - 1) * 3
    nt_end   = cds_start + (aa_end   * 3) - 1
"""
import argparse
import sys

from Bio import SeqIO
from Bio.Seq import Seq


def ungapped_to_column(aligned_seq):
    """Map 1-based ungapped position -> 0-based alignment column."""
    mapping = {}
    pos = 0
    for col, ch in enumerate(aligned_seq):
        if ch not in "-.":
            pos += 1
            mapping[pos] = col
    return mapping


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", required=True, help="per-species nucleotide alignment (FASTA)")
    ap.add_argument("--reference", required=True, help="reference sequence ID within that alignment")
    ap.add_argument("--name", required=True, help="protein name, e.g. 3D")
    ap.add_argument("--start", type=int, required=True, help="1-based ungapped reference nt start")
    ap.add_argument("--end", type=int, required=True, help="1-based ungapped reference nt end (inclusive)")
    ap.add_argument("--out", required=True, help="output protein FASTA")
    ap.add_argument("--max-ambiguous", type=float, default=0.02,
                    help="drop a strain if more than this fraction of its slice is N (default 0.02)")
    args = ap.parse_args()

    records = list(SeqIO.parse(args.alignment, "fasta"))
    if not records:
        sys.exit(f"No sequences found in {args.alignment}")

    ref = next((r for r in records if args.reference in r.id or args.reference in r.description), None)
    if ref is None:
        sys.exit(f"Reference {args.reference!r} not found. First few IDs: "
                 + ", ".join(r.id for r in records[:5]))

    colmap = ungapped_to_column(str(ref.seq))
    for p in (args.start, args.end):
        if p not in colmap:
            sys.exit(f"Position {p} is beyond the reference length ({max(colmap)} nt ungapped)")

    c0, c1 = colmap[args.start], colmap[args.end]
    span = args.end - args.start + 1
    print(f"{args.name}: reference nt {args.start}-{args.end} ({span} nt, {span/3:.1f} codons)")
    print(f"  -> alignment columns {c0}-{c1}")
    if span % 3:
        print(f"  WARNING: region length {span} is not a multiple of 3 -- check your boundaries")

    kept, dropped = [], []
    for rec in records:
        nt = str(rec.seq)[c0:c1 + 1].replace("-", "").replace(".", "").upper()

        n_amb = sum(nt.count(c) for c in "NRYKMSWBDHV")
        if not nt or n_amb / len(nt) > args.max_ambiguous:
            dropped.append((rec.id, f"{n_amb}/{len(nt)} ambiguous"))
            continue

        trimmed = nt[: len(nt) - (len(nt) % 3)]
        aa = str(Seq(trimmed).translate())
        aa_clean = aa.rstrip("*")

        if "*" in aa_clean:
            dropped.append((rec.id, f"internal stop at aa {aa_clean.index('*') + 1}"))
            continue

        rec.seq = Seq(aa_clean)
        rec.description = f"{args.name}"
        kept.append(rec)

    SeqIO.write(kept, args.out, "fasta")

    lengths = sorted({len(r.seq) for r in kept})
    print(f"  kept {len(kept)} strains, dropped {len(dropped)}")
    print(f"  protein lengths present: {lengths}")
    if len(lengths) > 1:
        print("  (length variation is normal -- MAFFT will handle it)")
    for sid, why in dropped:
        print(f"    DROPPED {sid}: {why}")
    print(f"  wrote {args.out}")


if __name__ == "__main__":
    main()
