# Methods notes

Condensed from the project's running command log. The full write-up is in the final report.

## Phase 1 — sampling

1,365 human-host complete genomes from NCBI Virus (835 RV-A, 143 RV-B, 387 RV-C), retrieved
December 2026. Exact within-species duplicates and one anomalously short RV-A record removed,
leaving 1,292. One genome kept per eligible type or curated analytical group, preferring complete
records with few ambiguous bases and a length near the species median: **107 representatives
(55 RV-A, 16 RV-B, 36 RV-C)**.

## Phase 2 — nucleotide conservation

Per-species alignment with **MUSCLE 5.3**, Super5 algorithm. Conservation per alignment column:

```
conservation = 1 − H / log2(4),   H = Shannon entropy over A/C/G/T
```

Gaps and ambiguous bases are excluded from the frequency counts and counted toward the gap
fraction. Columns with a gap fraction above 0.50, or with no valid bases, are masked. Percent
identity is the most common base divided by the number of real bases in that column.

For visualisation, scores are averaged in centred 101-column windows requiring at least half the
window usable.

### Statistics (jamovi 2.7.41, on unsmoothed scores)

- Capsid vs replication coding positions: two-sided Mann–Whitney U with rank-biserial *r*, Holm
  corrected across the three species — the only multiple-comparison family in the analysis.
  Positive *r* means the capsid group is **less** conserved.
- Kruskal–Wallis with ε² across the 11 coding regions, and separately across the four broad
  regions (5′ UTR, capsid, replication, 3′ UTR). Six omnibus tests, unadjusted; DSCF post-hoc
  comparisons carry their own correction.

### Robustness

100 random half-subsets per species (seed 469), recomputing conservation and rerunning every test.
Then rarefaction: 100 draws of 16 sequences each from RV-A and RV-C, matching RV-B's sample size,
keeping the original alignments and annotations.

## Phase 3 — phylogeny as a classification check

Single alignment of all 107 representatives, columns above 50% gaps removed → 7,101 sites.
**IQ-TREE 3.1.4**, model selection with ModelFinder, 1,000 ultrafast bootstrap and 1,000 SH-aLRT
replicates. The three species groups were recovered. 70 of 107 genomes failed the composition
test, which limits how far branch support should be read.

## Phase 4–5 — proteins and structures

The 11 mature coding regions were translated per strain; sequences with an internal stop or more
than 2% ambiguous bases were dropped (one 3A sequence, leaving 106 for that protein). Alignment
with **MAFFT v7.490** under `--auto`, which selected L-INS-i. Four alignments per protein: one per
species, one pooled across all retained representatives.

```
conservation = 1 − H / log2(20)
```

over the standard 20 amino acids, gaps and nonstandard characters excluded from the counts and
added to the gap fraction, columns above 0.50 gap fraction masked independently within each
alignment.

Each alignment column was matched back to the residue number of its own species reference before
colouring — all 33 model sequences matched their reference proteins exactly. Structures coloured
in **ChimeraX** from `.defattr` files.

**AlphaFold 3** (AlphaFold Server): five predictions per protein per species reference, 165 models
in total. Model 0 used for primary comparisons; mean Cα pLDDT and pTM recorded for each.

## Phase 6 — exposure and pockets

Heavy-atom solvent-accessible surface area per isolated chain, 1.40 Å probe, 960 sphere points per
atom. Relative solvent accessibility is the residue area over its amino-acid-specific maximum on
the **Tien et al. (2013)** scale. Spearman correlations between RSA and conservation computed
separately per model and scoring scope; residues in masked columns carry no score and are excluded
throughout.

**P2Rank 2.6-alpha** predicted pockets from structure using the AlphaFold profile, with sequence
conservation and the B-factor feature switched off — so pocket prediction is independent of the
conservation data it is later compared against.

Pocket vs non-pocket conservation was compared **within five RSA strata** (cut points 0.10, 0.25,
0.50, 0.75), differences averaged with weights by the number of pocket residues per stratum, and
the whole comparison repeated restricting both groups to Cα pLDDT ≥ 70.

A reference pocket counted as recurrent when its membership matched a pocket in each of the four
alternative models of the same sequence (Jaccard ≥ 0.50). Cross-species correspondence required
≥ 3 shared positions, Jaccard ≥ 0.50 and shared-position Cα RMSD ≤ 4 Å. Experimental comparison
used a 4.5 Å heavy-atom contact definition.

## Validation record

Before any conservation number was used, the calculation was checked two independent ways
(`scripts/verify_numpy.py`):

**Known-answer tests** — columns whose entropy is computable by hand:

| Column | Expected H (bits) | Result |
|---|---|---|
| `AAAAAAAA` | 0.00 | exact |
| `AAAAGGGG` | 1.00 | exact |
| `AACCGGTT` | 2.00 | exact |
| `AAAACCGT` | 1.75 | exact |

and for percent identity, `AAAA----` → 1.0, confirming gaps are excluded from the denominator.

**Independent recomputation** — the column-by-column loop re-implemented as a vectorised
whole-matrix calculation and compared across all ~7,000 real columns of each alignment.
Maximum absolute difference: 0.00e+00.

Both parts passed for all three species.
