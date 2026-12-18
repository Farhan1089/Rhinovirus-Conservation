#!/usr/bin/env python3
"""Verify step1_conservation.py using only numpy.
 (A) entropy known-answer tests        (B) entropy independent recompute
 (C) percent-identity known-answer tests + independent recompute."""
import sys, importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location("s1", "step1_conservation.py")
s1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s1)

def metric(col, idx):
    return s1.column_conservation(np.array(list(col), dtype="<U1"))[idx]

allok = True

print("(A) entropy known-answer tests (must equal the hand value):")
for col, expected in [("AAAAAAAA", 0.0), ("AAAAGGGG", 1.0),
                      ("AACCGGTT", 2.0), ("AAAACCGT", 1.75)]:
    got = metric(col, 3); ok = abs(got - expected) < 1e-12; allok &= ok
    print(f"    {col}: expected {expected}, got {got:.6f}  {'OK' if ok else 'MISMATCH'}")

print("(C) percent-identity known-answer tests (must equal the hand value):")
for col, expected in [("AAAAAAAA", 1.0), ("AAAAGGGG", 0.5), ("AACCGGTT", 0.25),
                      ("AAAACCGT", 0.5), ("AAAA----", 1.0)]:
    got = metric(col, 5); ok = abs(got - expected) < 1e-12; allok &= ok
    print(f"    {col}: expected {expected}, got {got:.6f}  {'OK' if ok else 'MISMATCH'}")

ids, mat = s1.read_fasta(sys.argv[1]); ncol = mat.shape[1]
BASES = np.array(list("ACGT"))
counts = np.stack([(mat == b).sum(0) for b in BASES]).astype(float)
tot = counts.sum(0)
p = np.divide(counts, tot, out=np.zeros_like(counts), where=tot > 0)
with np.errstate(divide="ignore", invalid="ignore"):
    H_vec = -np.where(p > 0, p * np.log2(p), 0.0).sum(0)
H_vec[tot == 0] = np.nan
pid_vec = np.divide(counts.max(0), tot, out=np.full(ncol, np.nan), where=tot > 0)

H_loop   = np.array([s1.column_conservation(mat[:, j])[3] for j in range(ncol)])
pid_loop = np.array([s1.column_conservation(mat[:, j])[5] for j in range(ncol)])
okH = ~np.isnan(H_vec) & ~np.isnan(H_loop)
okP = ~np.isnan(pid_vec) & ~np.isnan(pid_loop)
dH = np.abs(H_vec[okH] - H_loop[okH]).max()
dP = np.abs(pid_vec[okP] - pid_loop[okP]).max()
print(f"(B) entropy        : {okH.sum()} columns, max diff (loop vs vectorized) = {dH:.2e}")
print(f"    percent identity: {okP.sum()} columns, max diff (loop vs vectorized) = {dP:.2e}")
print("ALL CHECKS PASS" if allok and dH < 1e-9 and dP < 1e-9 else "CHECK FAILED")
