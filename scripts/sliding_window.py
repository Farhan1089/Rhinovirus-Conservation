#!/usr/bin/env python3
"""
BIOL 469 - Phase 2: sliding-window smoothing of per-column conservation,
mapped onto a reference genome's annotation (5' UTR, capsid, replication, 3' UTR).

For each species it:
  1. computes per-column conservation from the alignment (1 - H/2, Shannon entropy
     over A/C/G/T) and percent identity, masking mostly-gap columns as NaN
     -- OR loads your own per-column scores with --scores
  2. smooths with a centred sliding window that ignores masked columns
  3. maps every alignment column to a position in a reference genome that is IN the
     alignment, and labels each column with its gene/region from that genome's GenBank file
  4. writes a per-column table (<prefix>_conservation_by_column.csv) for the stats step
  5. draws one stacked figure (Fig 2) with a panel per species

Usage (one --species per species: label, aligned FASTA, GenBank file of the reference):
  python3 sliding_window.py \
      --species RV-A RVA_aligned.fasta RVA_ref.gb \
      --species RV-B RVB_aligned.fasta RVB_ref.gb \
      --species RV-C RVC_aligned.fasta RVC_ref.gb \
      --window 101 --out fig2

The GenBank file's accession (e.g. KY342345.1) must match one sequence ID in that
species' alignment. That sequence becomes the coordinate reference.

If the reference's GenBank record has no mat_peptide features, pass a .tsv instead
of the .gb file:
    KY342345.1
    5' UTR<TAB>1<TAB>620
    VP4<TAB>621<TAB>827
    ...
    3' UTR<TAB>7125<TAB>7184
Region names VP4/VP2/VP3/VP1/VP0 are grouped as capsid; 2A-3D as replication.
"""
import argparse
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import SeqIO

CAPSID = ["VP4", "VP2", "VP3", "VP1"]
REPLICATION = ["2A", "2B", "2C", "3A", "3B", "3C", "3D"]
GROUP_COLOURS = {"5' UTR": "#d9d9d9", "capsid": "#9ecae1",
                 "replication": "#fdd0a2", "3' UTR": "#d9d9d9"}


# ---------- conservation ----------------------------------------------------------
def load_alignment(path):
    recs = list(SeqIO.parse(path, "fasta"))
    if not recs:
        sys.exit(f"No sequences in {path}")
    ids = [r.id for r in recs]
    arr = np.array([list(str(r.seq).upper()) for r in recs])
    if len({len(r.seq) for r in recs}) != 1:
        sys.exit(f"{path}: sequences are not all the same length - is it aligned?")
    return ids, arr


def column_conservation(arr, max_gap_frac=0.5):
    """1 - H/2 (H = Shannon entropy in bits over ACGT) and percent identity per column.
    Gaps and ambiguous bases are left out of the counts; columns with more than
    max_gap_frac gaps are set to NaN."""
    n_seq = arr.shape[0]
    counts = np.stack([(arr == b).sum(axis=0) for b in "ACGT"])  # 4 x L
    gaps = (arr == "-").sum(axis=0)
    valid = counts.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = counts / valid
        H = -np.nansum(np.where(p > 0, p * np.log2(p), 0.0), axis=0)
        cons = 1 - H / 2.0
        pid = counts.max(axis=0) / valid
    mask = (gaps / n_seq > max_gap_frac) | (valid == 0)
    cons[mask] = np.nan
    pid[mask] = np.nan
    return cons, pid


def smooth(values, window, min_frac=0.5):
    """Centred rolling mean that skips NaN; a window needs >= min_frac usable columns."""
    s = pd.Series(values)
    return s.rolling(window, center=True,
                     min_periods=max(1, int(np.ceil(window * min_frac)))).mean().to_numpy()


# ---------- annotation -------------------------------------------------------------
def normalise_name(feat):
    """Turn a mat_peptide qualifier into VP4/VP2/.../3D where possible."""
    q = feat.qualifiers
    text = " ".join(q.get("product", []) + q.get("note", []) + q.get("gene", []))
    m = re.search(r"\b(VP[1-4]|[23][A-D])\b", text, re.I)
    if m:
        return m.group(1).upper()
    if re.search(r"VP0", text, re.I):
        return "VP0"
    return text.strip() or "peptide"


def regions_from_tsv(path):
    """Tab-separated file: first line = reference accession, then one line per region:
    name<TAB>start<TAB>end (1-based, inclusive, in the reference genome's coordinates)."""
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    ref_id = lines[0].split("\t")[0].strip()
    regions = []
    for l in lines[1:]:
        name, a, b = l.split("\t")[:3]
        regions.append((name.strip(), int(a), int(b)))
    return ref_id, sorted(regions, key=lambda r: r[1])


def regions_from_genbank(gb_path):
    if not gb_path.endswith((".gb", ".gbk", ".genbank")):
        return regions_from_tsv(gb_path)
    rec = SeqIO.read(gb_path, "genbank")
    L = len(rec.seq)
    cds = [f for f in rec.features if f.type == "CDS"]
    peps = [f for f in rec.features if f.type == "mat_peptide"]
    if not cds:
        sys.exit(f"{gb_path}: no CDS feature - pick a reference with a polyprotein annotation")
    start = min(int(f.location.start) for f in cds) + 1   # 1-based
    end = max(int(f.location.end) for f in cds)
    regions = [("5' UTR", 1, start - 1)]
    if peps:
        for f in sorted(peps, key=lambda f: int(f.location.start)):
            regions.append((normalise_name(f), int(f.location.start) + 1, int(f.location.end)))
    else:
        print(f"  warning: {gb_path} has no mat_peptide features; only UTRs + polyprotein labelled")
        regions.append(("polyprotein", start, end))
    regions.append(("3' UTR", end + 1, L))
    return rec.id, regions


def group_of(name):
    if name in ("5' UTR", "3' UTR"):
        return name
    if name in CAPSID or name == "VP0":
        return "capsid"
    if name in REPLICATION:
        return "replication"
    return "other"


def column_to_ref_pos(ref_row):
    """1-based reference position for each column (gap columns get the previous base)."""
    is_base = ref_row != "-"
    pos = np.cumsum(is_base)
    return pos, is_base


# ---------- main -------------------------------------------------------------------
def process(label, aln_path, gb_path, window, max_gap, scores_path):
    ids, arr = load_alignment(aln_path)
    ref_id, regions = regions_from_genbank(gb_path)
    match = [i for i, s in enumerate(ids) if s.split()[0] == ref_id or s.split(".")[0] == ref_id.split(".")[0]]
    if not match:
        sys.exit(f"{label}: reference {ref_id} from {gb_path} is not in {aln_path}. "
                 f"Pick a representative that is in the alignment and download its GenBank record.")
    ref_row = arr[match[0]]

    cons, pid = column_conservation(arr, max_gap)
    if scores_path:  # use your own per-column conservation instead
        own = np.loadtxt(scores_path, delimiter="," if scores_path.endswith(".csv") else None) \
            if not scores_path.endswith(".npy") else np.load(scores_path)
        if len(own) != arr.shape[1]:
            sys.exit(f"{scores_path} has {len(own)} values but the alignment has {arr.shape[1]} columns")
        cons = own.astype(float)

    ref_pos, is_base = column_to_ref_pos(ref_row)
    region = np.array(["(ref gap)"] * len(ref_pos), dtype=object)
    for name, a, b in regions:
        sel = is_base & (ref_pos >= a) & (ref_pos <= b)
        region[sel] = name

    df = pd.DataFrame({
        "species": label, "column": np.arange(1, arr.shape[1] + 1),
        "ref_pos": ref_pos, "ref_has_base": is_base, "region": region,
        "group": [group_of(r) for r in region],
        "conservation": cons, "percent_identity": pid,
        f"conservation_smoothed_w{window}": smooth(cons, window),
    })
    print(f"{label}: {arr.shape[0]} seqs x {arr.shape[1]} cols, reference {ref_id} "
          f"({ref_pos[-1]} nt), {np.isnan(cons).sum()} columns masked, "
          f"mean conservation {np.nanmean(cons):.3f}")
    return df, regions, ref_id


def plot(results, window, out):
    fig, axes = plt.subplots(len(results), 1, figsize=(11, 2.6 * len(results)), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, (label, df, regions, ref_id) in zip(axes, results):
        for name, a, b in regions:
            if b < a:
                continue
            ax.axvspan(a, b, color=GROUP_COLOURS.get(group_of(name), "#eeeeee"), alpha=0.5, lw=0)
            ax.text((a + b) / 2, 1.02, name, ha="center", va="bottom", fontsize=7,
                    transform=ax.get_xaxis_transform())
        x = df["ref_pos"]
        ax.plot(x, df["conservation"], color="0.6", lw=0.3, alpha=0.5, label="per column")
        ax.plot(x, df[f"conservation_smoothed_w{window}"], color="black", lw=1.2,
                label=f"{window}-nt window mean")
        ax.set_xlim(1, df["ref_pos"].max())
        ax.set_ylim(0, 1.05)
        ax.set_ylabel("Conservation\n(1 − H/2)")
        ax.set_title(f"{label}  (coordinates: {ref_id})", loc="left", fontsize=9, pad=14)
    axes[-1].set_xlabel("Position in reference genome (nt)")
    axes[0].legend(loc="lower right", fontsize=7, frameon=False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=300)
    print(f"Saved {out}.png and {out}.pdf")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", nargs=3, action="append", required=True,
                    metavar=("LABEL", "ALIGNED_FASTA", "REF_GENBANK"))
    ap.add_argument("--window", type=int, default=101, help="window size in columns (odd; default 101)")
    ap.add_argument("--max-gap", type=float, default=0.5, help="mask columns with more gaps than this fraction")
    ap.add_argument("--scores", nargs="*", default=None,
                    help="optional: your own per-column conservation files (.npy/.txt/.csv), one per --species, same order")
    ap.add_argument("--out", default="fig2_conservation")
    a = ap.parse_args()
    if a.window % 2 == 0:
        a.window += 1
        print(f"window must be odd for a centred window; using {a.window}")
    if a.scores and len(a.scores) != len(a.species):
        sys.exit("--scores needs one file per --species")

    results, tables = [], []
    for i, (label, aln, gb) in enumerate(a.species):
        df, regions, ref_id = process(label, aln, gb, a.window, a.max_gap,
                                      a.scores[i] if a.scores else None)
        results.append((label, df, regions, ref_id))
        tables.append(df)
    pd.concat(tables).to_csv(f"{a.out}_conservation_by_column.csv", index=False)
    print(f"Saved {a.out}_conservation_by_column.csv")
    plot(results, a.window, a.out)


if __name__ == "__main__":
    main()
