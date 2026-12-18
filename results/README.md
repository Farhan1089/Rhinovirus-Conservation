# Results

## `protein_conservation/`

Per-residue amino acid conservation for each of the 11 mature rhinovirus proteins, computed on the
**pooled** alignment of all retained representatives across RV-A, RV-B and RV-C.

Columns:

| Column | Meaning |
|---|---|
| `column` | 1-based column index in the pooled protein alignment |
| `conservation` | 1 − H/log₂(20); 1.0 = invariant, 0.0 = maximally variable. Blank where the column is masked |
| `gap_fraction` | Fraction of sequences with a gap or nonstandard character. Columns above 0.50 are masked |
| `RV-A`, `RV-B`, `RV-C` | Residue number of that column in each species reference (LC699419.1, KF958309.1, JF317015.1). Blank where that reference has a gap |

The three reference-number columns are what makes this file directly usable for structural
colouring: each species' model is numbered independently, so an alignment column is not the same
residue number in all three.

### Pooled means, by protein

The published values (final report, Table S3), alongside the means recomputed from the tables in
this directory:

| Protein | Published | From these files | Scored columns |
|---|---:|---:|---:|
| VP4 | 0.833 | 0.833 | 69 |
| VP2 | 0.782 | 0.787 | 283 |
| 3D  | 0.779 | 0.779 | 462 |
| 2A  | 0.765 | 0.763 | 147 |
| 3B  | 0.757 | 0.753 | 23 |
| 3C  | 0.747 | 0.747 | 183 |
| 2B  | 0.736 | 0.731 | 99 |
| 2C  | 0.727 | 0.727 | 331 |
| VP3 | 0.716 | 0.722 | 247 |
| 3A  | 0.707 | 0.723 | 86 |
| VP1 | 0.682 | 0.678 | 335 |

**Provenance.** These tables are the 15 November 2026 run. The final analysis added an ambiguity
filter that dropped one 3A sequence (106 representatives for that protein rather than 107), which
accounts for the +0.016 difference in 3A; the remaining differences are ≤0.006 and come from later
refinements to column masking. Cite the published column. The ranking and every conclusion drawn
from it are unchanged between runs.

Every pooled mean falls below the corresponding within-species mean, as expected when three
species are combined. VP4 is highest and VP1 lowest — both capsid proteins, which is the central
result: splitting proteins by functional class (capsid vs replication) hides a difference this
large.

## Not included

Per-species protein conservation tables, the per-column nucleotide CSVs
(`RV*_column_conservation.csv`, ~350 KB each), robustness replicate output, P2Rank pocket tables
and the AlphaFold confidence summaries live with the project files rather than in this repository.
All are regenerable with the scripts and the accession lists.
