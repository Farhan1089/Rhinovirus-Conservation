#!/usr/bin/env python3
"""
Find the nucleotide coordinates of a protein within a reference sequence.

Use this when you already have the protein's amino-acid sequence (for 3D you
do -- it is inside the AlphaFold job_request.json you submitted) and you need
the --start/--end values for extract_protein_regions.py.

It translates the ungapped reference in all three forward frames and locates
the protein by exact substring match, then reports 1-based inclusive
nucleotide coordinates in the UNGAPPED reference -- exactly what
extract_protein_regions.py expects.

Usage:
  # protein sequence straight from the AlphaFold job request
  python3 find_coords.py --alignment rvA_aln.fasta --reference LC699419.1 \
      --job-request fold_rva_lc699419_3d_job_request.json --name 3D

  # or from a plain FASTA / raw sequence
  python3 find_coords.py --alignment rvA_aln.fasta --reference LC699419.1 \
      --protein-fasta my3D.faa --name 3D
"""
import argparse
import json
import sys

from Bio import SeqIO
from Bio.Seq import Seq


def protein_from_job_request(path):
    data = json.load(open(path))
    rec = data[0] if isinstance(data, list) else data
    chains = rec.get("sequences", [])
    if not chains:
        sys.exit(f"No sequences found in {path}")
    if len(chains) > 1:
        print(f"  note: {len(chains)} entities in that job; using the first")
    chain = chains[0].get("proteinChain") or chains[0].get("protein") or {}
    seq = chain.get("sequence")
    if not seq:
        sys.exit(f"Could not read a protein sequence out of {path}")
    return seq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", required=True, help="nucleotide alignment containing the reference")
    ap.add_argument("--reference", required=True, help="reference sequence ID")
    ap.add_argument("--name", default="protein", help="label for the output line")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--job-request", help="AlphaFold *_job_request.json")
    g.add_argument("--protein-fasta", help="FASTA holding the protein sequence")
    g.add_argument("--protein-seq", help="the amino-acid sequence itself")
    args = ap.parse_args()

    if args.job_request:
        prot = protein_from_job_request(args.job_request)
    elif args.protein_fasta:
        prot = str(next(SeqIO.parse(args.protein_fasta, "fasta")).seq)
    else:
        prot = args.protein_seq
    prot = prot.strip().upper().replace("*", "")

    ref = None
    for rec in SeqIO.parse(args.alignment, "fasta"):
        if args.reference in rec.id or args.reference in rec.description:
            ref = rec
            break
    if ref is None:
        sys.exit(f"Reference {args.reference!r} not found in {args.alignment}")

    nt = str(ref.seq).replace("-", "").replace(".", "").upper()
    print(f"reference {ref.id}: {len(nt)} nt ungapped")
    print(f"looking for {args.name}: {len(prot)} aa, starts {prot[:10]}...")

    for frame in (0, 1, 2):
        aa = str(Seq(nt[frame: len(nt) - ((len(nt) - frame) % 3)]).translate())
        idx = aa.find(prot)
        if idx == -1:
            continue
        start = frame + idx * 3 + 1              # 1-based inclusive
        end = start + len(prot) * 3 - 1
        print(f"\n  FOUND in frame {frame}")
        print(f"  nucleotide coordinates: {start}-{end}  ({end - start + 1} nt)")
        print(f"\n  --name {args.name} --start {start} --end {end}")
        return

    print("\n  NOT FOUND by exact match.")
    print("  Most likely the protein came from a different record than this reference,")
    print("  or the sequence was edited after extraction. Check that the job_request")
    print("  you passed corresponds to this reference.")
    sys.exit(1)


if __name__ == "__main__":
    main()
