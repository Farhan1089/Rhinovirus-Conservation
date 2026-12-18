#!/usr/bin/env python3
"""
BIOL 469 - Phase 2, Step 9: robustness check
=============================================
Re-runs the conservation statistics on random subsets of sequences to see
whether the patterns from the full data hold.

  Part 0  Full-data check: recomputes conservation from the alignments with ALL
          sequences and confirms it matches fig2_conservation_by_column.csv and
          your jamovi results (Mann-Whitney r, Kruskal-Wallis epsilon-squared).
  Part 1  Half-subsets: 100 random halves of each species' sequences
          (RV-A 27, RV-B 8, RV-C 18). Conservation is recomputed on each half,
          then Mann-Whitney (capsid vs replication), Kruskal-Wallis (11 proteins)
          and Kruskal-Wallis (4 regions) are rerun.
  Part 2  Rarefaction: RV-A and RV-C cut down to 16 sequences (RV-B's size)
          100 times each, to see whether RV-B's higher mean conservation is
          partly a sample-size effect.

Region labels (VP1, 2C, 5' UTR ...) come from fig2_conservation_by_column.csv,
so no reference/annotation files are needed. Conservation = 1 - H/2 over A/C/G/T,
columns with >50% gaps masked - the same rules as sliding_window.py.
Effect-size signs match jamovi: positive rank-biserial r = capsid LESS conserved.

Usage (from ~/PRJ469):
  python3 robustness_check.py \
      --labels fig2_conservation_by_column.csv \
      --alignment RV-A=RVA_aligned.fasta \
      --alignment RV-B=RVB_aligned.fasta \
      --alignment RV-C=RVC_aligned.fasta

Options: --reps 100  --seed 469  --rarefy-to 16  --outdir robustness_out
Needs numpy, pandas, scipy.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, rankdata

CAPSID = ["VP4", "VP2", "VP3", "VP1"]
REPLICATION = ["2A", "2B", "2C", "3A", "3B", "3C", "3D"]
PROTEINS = CAPSID + REPLICATION
REF_GAP = "(ref gap)"
FIVE_UTR = "5' UTR"
CODE = {"A": 0, "C": 1, "G": 2, "T": 3, "-": 4}   # anything else -> 5 (ambiguous)


# ---------- input ------------------------------------------------------------------
def read_alignment(path):
    seqs, cur = [], []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.upper())
    if cur:
        seqs.append("".join(cur))
    if not seqs:
        sys.exit(f"No sequences found in {path}")
    if len({len(s) for s in seqs}) != 1:
        sys.exit(f"{path}: sequences are not all the same length - is it aligned?")
    lut = np.full(256, 5, dtype=np.int8)
    for ch, c in CODE.items():
        lut[ord(ch)] = c
    return np.stack([lut[np.frombuffer(s.encode(), dtype=np.uint8)] for s in seqs])


# ---------- conservation (same rules as sliding_window.py) -------------------------
def conservation(arr, max_gap_frac=0.5):
    n_seq = arr.shape[0]
    counts = np.stack([(arr == b).sum(axis=0) for b in range(4)]).astype(float)
    gaps = (arr == 4).sum(axis=0)
    valid = counts.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = counts / valid
        H = -np.nansum(np.where(p > 0, p * np.log2(p), 0.0), axis=0)
    cons = 1 - H / 2.0
    cons[(gaps / n_seq > max_gap_frac) | (valid == 0)] = np.nan
    return cons


# ---------- statistics --------------------------------------------------------------
def run_tests(cons, region, group):
    """All three tests on one set of per-column conservation scores."""
    ok = ~np.isnan(cons)
    out = {}

    # Mann-Whitney: capsid vs replication
    cap = cons[ok & (group == "capsid")]
    rep = cons[ok & (group == "replication")]
    U, p = mannwhitneyu(cap, rep, alternative="two-sided")
    out.update(n_capsid=len(cap), n_replication=len(rep),
               median_capsid=np.median(cap), median_replication=np.median(rep),
               mw_U=U, mw_p=p,
               mw_r=1 - 2 * U / (len(cap) * len(rep)))   # jamovi sign: + = capsid lower

    # Kruskal-Wallis: 11 proteins
    sel = ok & np.isin(region, PROTEINS)
    vals, labs = cons[sel], region[sel]
    present = [g for g in PROTEINS if (labs == g).any()]
    H, p = kruskal(*[vals[labs == g] for g in present])
    ranks = rankdata(vals)
    mean_rank = {g: ranks[labs == g].mean() for g in present}
    order = sorted(present, key=lambda g: mean_rank[g], reverse=True)  # most -> least conserved
    out.update(kw_prot_H=H, kw_prot_p=p, kw_prot_eps2=H / (len(vals) - 1),
               top_protein=order[0], bottom_protein=order[-1],
               vp4_rank=order.index("VP4") + 1 if "VP4" in order else np.nan,
               vp1_rank=order.index("VP1") + 1 if "VP1" in order else np.nan)

    # Kruskal-Wallis: 4 regions (5' UTR, capsid, replication, 3' UTR)
    sel = ok & (region != REF_GAP)
    vals, labs = cons[sel], group[sel]
    present = [g for g in pd.unique(labs)]
    H, p = kruskal(*[vals[labs == g] for g in present])
    ranks = rankdata(vals)
    mean_rank = {g: ranks[labs == g].mean() for g in present}
    out.update(kw_reg_H=H, kw_reg_p=p, kw_reg_eps2=H / (len(vals) - 1),
               top_region=max(mean_rank, key=mean_rank.get))
    return out


def q(x, lo=2.5, hi=97.5):
    x = np.asarray(x, dtype=float)
    return f"{np.median(x):.4f} [{np.percentile(x, lo):.4f}, {np.percentile(x, hi):.4f}]"


# ---------- main --------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--labels", required=True, help="fig2_conservation_by_column.csv")
    ap.add_argument("--alignment", action="append", required=True, metavar="SPECIES=FASTA")
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--seed", type=int, default=469)
    ap.add_argument("--rarefy-to", type=int, default=16)
    ap.add_argument("--outdir", default="robustness_out")
    a = ap.parse_args()

    out = Path(a.outdir)
    out.mkdir(exist_ok=True)
    rng = np.random.default_rng(a.seed)
    labels = pd.read_csv(a.labels)
    report = []

    def say(s=""):
        print(s)
        report.append(s)

    say(f"Robustness check  |  seed {a.seed}  |  {a.reps} replicates")
    data = {}
    for item in a.alignment:
        sp, path = item.split("=", 1)
        arr = read_alignment(path)
        lab = labels[labels["species"] == sp].sort_values("column")
        if len(lab) == 0:
            sys.exit(f"Species '{sp}' not found in {a.labels} (it has: {sorted(labels.species.unique())})")
        if len(lab) != arr.shape[1]:
            sys.exit(f"{sp}: {path} has {arr.shape[1]} columns but {a.labels} has {len(lab)} rows")
        data[sp] = (arr, lab["region"].to_numpy(object), lab["group"].to_numpy(object),
                    lab["conservation"].to_numpy(float))

    # ---- Part 0: full data must reproduce earlier results ----
    say("\n=== Part 0: full-data check (compare with jamovi) ===")
    full = {}
    for sp, (arr, region, group, csv_cons) in data.items():
        cons = conservation(arr)
        same_mask = np.array_equal(np.isnan(cons), np.isnan(csv_cons))
        diff = np.nanmax(np.abs(cons - csv_cons))
        if not same_mask or diff > 1e-6:
            sys.exit(f"{sp}: recomputed conservation does NOT match the CSV "
                     f"(masks match: {same_mask}, max diff {diff:.2g}). Wrong FASTA for this species?")
        r = run_tests(cons, region, group)
        full[sp] = (r, np.nanmean(cons))
        say(f"{sp}: {arr.shape[0]} seqs | matches CSV | mean cons {np.nanmean(cons):.3f} | "
            f"MW r {r['mw_r']:.4f} (p {r['mw_p']:.3g}) | KW proteins eps2 {r['kw_prot_eps2']:.4f} | "
            f"KW regions eps2 {r['kw_reg_eps2']:.5f} | top protein {r['top_protein']} | "
            f"top region {r['top_region']}")

    # ---- Part 1: random half-subsets ----
    say(f"\n=== Part 1: {a.reps} random half-subsets per species ===")
    rows = []
    for sp, (arr, region, group, _) in data.items():
        n = arr.shape[0]
        k = n // 2
        for i in range(a.reps):
            idx = rng.choice(n, size=k, replace=False)
            r = run_tests(conservation(arr[idx]), region, group)
            rows.append(dict(species=sp, rep=i + 1, n_seqs=k, **r))
    half = pd.DataFrame(rows)
    half.to_csv(out / "half_subset_replicates.csv", index=False)

    for sp, d in half.groupby("species", sort=False):
        fr = full[sp][0]
        say(f"\n{sp}  ({d.n_seqs.iloc[0]} of {data[sp][0].shape[0]} sequences per half)")
        say(f"  Mann-Whitney r (full {fr['mw_r']:.4f}):  median [95% range] {q(d.mw_r)}")
        say(f"    capsid less conserved (r > 0) in {(d.mw_r > 0).mean():.0%} of halves; "
            f"p < .05 in {(d.mw_p < .05).mean():.0%}")
        say(f"  KW proteins eps2 (full {fr['kw_prot_eps2']:.4f}):  {q(d.kw_prot_eps2)};  "
            f"p < .05 in {(d.kw_prot_p < .05).mean():.0%}")
        say(f"    VP4 ranked most conserved in {(d.vp4_rank == 1).mean():.0%}, "
            f"top 2 in {(d.vp4_rank <= 2).mean():.0%} of halves")
        say(f"    VP1 ranked in the bottom 3 of 11 in {(d.vp1_rank >= 9).mean():.0%} of halves")
        say(f"    most common top protein: {d.top_protein.value_counts().idxmax()} "
            f"({d.top_protein.value_counts().max() / len(d):.0%})")
        say(f"  KW regions eps2 (full {fr['kw_reg_eps2']:.5f}):  {q(d.kw_reg_eps2)};  "
            f"p < .05 in {(d.kw_reg_p < .05).mean():.0%}")
        say(f"    5' UTR most conserved region in {(d.top_region == FIVE_UTR).mean():.0%} of halves")

    # ---- Part 2: rarefaction to the smallest species ----
    say(f"\n=== Part 2: mean conservation with every species at {a.rarefy_to} sequences ===")
    rrows = []
    for sp, (arr, region, group, _) in data.items():
        n = arr.shape[0]
        if n < a.rarefy_to:
            say(f"{sp}: only {n} sequences, skipped")
            continue
        if n == a.rarefy_to:
            say(f"{sp}: already {n} sequences -> mean conservation {full[sp][1]:.3f} (no subsampling needed)")
            rrows.append(dict(species=sp, rep=0, n_seqs=n, mean_conservation=full[sp][1]))
            continue
        vals = []
        for i in range(a.reps):
            idx = rng.choice(n, size=a.rarefy_to, replace=False)
            m = np.nanmean(conservation(arr[idx]))
            vals.append(m)
            rrows.append(dict(species=sp, rep=i + 1, n_seqs=a.rarefy_to, mean_conservation=m))
        say(f"{sp}: full ({n} seqs) {full[sp][1]:.3f}  ->  at {a.rarefy_to} seqs {q(vals)}")
    pd.DataFrame(rrows).to_csv(out / "rarefaction_replicates.csv", index=False)

    (out / "robustness_summary.txt").write_text("\n".join(report) + "\n")
    say(f"\nSaved: {out}/robustness_summary.txt, half_subset_replicates.csv, rarefaction_replicates.csv")


if __name__ == "__main__":
    main()
