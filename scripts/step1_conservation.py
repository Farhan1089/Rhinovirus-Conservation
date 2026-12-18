#!/usr/bin/env python3
"""Phase 2, Step 1: conservation at each alignment column (entropy / percent identity)."""
import sys, math
from pathlib import Path
import numpy as np

BASES = ("A", "C", "G", "T")
GAP = set("-.")


def read_fasta(path):
    ids, seqs, cur = [], [], []
    for line in open(path):
        line = line.rstrip("\n")
        if not line:
            continue
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur)); cur = []
            ids.append(line[1:].split()[0])
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        sys.exit(f"{path}: sequences differ in length {sorted(lengths)} — not an alignment?")
    return ids, np.array([list(s.upper()) for s in seqs], dtype="<U1")


def column_conservation(col):
    n = col.size
    counts = {b: int(np.count_nonzero(col == b)) for b in BASES}
    n_gap = int(np.isin(col, list(GAP)).sum())
    n_base = sum(counts.values())
    gap_frac = n_gap / n
    if n_base == 0:
        return counts, n_gap, gap_frac, float("nan"), float("nan"), float("nan")
    H = 0.0
    for b in BASES:
        if counts[b]:
            p = counts[b] / n_base
            H -= p * math.log2(p)
    conservation = 1.0 - H / math.log2(4)
    pct_identity = max(counts.values()) / n_base
    return counts, n_gap, gap_frac, H, conservation, pct_identity


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python3 step1_conservation.py SP=aln.fasta [SP2=aln2.fasta ...]")
    for arg in sys.argv[1:]:
        if "=" not in arg:
            sys.exit(f"expected SPECIES=path, got '{arg}'")
        sp, path = arg.split("=", 1)
        ids, mat = read_fasta(Path(path))
        nseq, ncol = mat.shape
        print(f"\n=== {sp}: {nseq} sequences x {ncol} alignment columns ===")
        out = Path(f"{sp}_column_conservation.csv")
        cons_list, pid_list, gap_list = [], [], []
        with open(out, "w") as fh:
            fh.write("column,A,C,G,T,gap,gap_frac,n_bases,shannon_entropy_bits,"
                     "conservation,pct_identity\n")
            for j in range(ncol):
                counts, n_gap, gap_frac, H, cons, pid = column_conservation(mat[:, j])
                fh.write(f"{j+1},{counts['A']},{counts['C']},{counts['G']},{counts['T']},"
                         f"{n_gap},{gap_frac:.4f},{counts['A']+counts['C']+counts['G']+counts['T']},"
                         f"{H:.4f},{cons:.4f},{pid:.4f}\n")
                cons_list.append(cons); pid_list.append(pid); gap_list.append(gap_frac)
        cons = np.array(cons_list); pid = np.array(pid_list); gap = np.array(gap_list)
        valid = ~np.isnan(cons)
        lowgap = valid & (gap <= 0.5)
        print(f"  wrote {out}")
        print(f"  columns with data: {valid.sum()}  |  usable (<=50% gaps): {lowgap.sum()}")
        print(f"  mean conservation (usable cols): {np.nanmean(cons[lowgap]):.3f}")
        print(f"  perfectly conserved columns (entropy 0): {int(np.count_nonzero(cons[valid] == 1.0))}")
        print(f"  mean percent identity (usable cols): {np.nanmean(pid[lowgap]):.3f}")


if __name__ == "__main__":
    main()
