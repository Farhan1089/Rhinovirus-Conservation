# Genome-wide conservation and structural analysis across rhinovirus A, B and C

Comparative genomics of 107 human rhinovirus genomes, mapping nucleotide and amino acid
conservation onto AlphaFold 3 structures to ask whether predicted ligand-binding pockets
are more conserved than the rest of the protein surface — and therefore whether they are
plausible broad-spectrum antiviral targets.

**Farhan Hossain & Cecilia Liang** · BIOL 469 (Genomics) final project · University of Waterloo · Fall 2026

---

## The question

No rhinovirus-specific antiviral has been approved, and a drug that works against only one
of the three species has limited clinical value. A broad-spectrum target has to be conserved
across RV-A, RV-B and RV-C. So:

1. Which parts of the rhinovirus genome are most conserved, within and across species?
2. Do conserved residues sit in structurally meaningful places rather than scattered at random?
3. Do structurally predicted binding pockets carry more conservation than other residues at
   the same level of solvent exposure?

## Headline findings

**Averaging by functional class hides the real signal.** The usual capsid-vs-replication split
was statistically significant in only one of three species (RV-A, Holm-adjusted *p* = 0.044)
and the effect was small in all three. Split instead by individual protein and the differences
are clear: **VP4 was the most conserved of the 11 mature proteins in all three species, and VP1
was among the least** — both of them capsid proteins. VP4 sits on the inner face of the
assembled capsid; VP1 is exposed to antibodies on the outside.

**Conservation tracks burial.** Across 33 reference models, the correlation between relative
solvent accessibility and conservation was negative in 30 (median Spearman ρ = −0.190):
buried residues are more conserved, as expected, though the relationship is weak.

**Predicted pockets are conserved beyond what burial explains.** P2Rank found 68 pockets
across 21 of 33 models. After stratifying by solvent accessibility — so pockets are compared
only with equally buried non-pocket residues — **pocket residues were more conserved in all 21
evaluable models** (median difference +0.0624 within-species, +0.0816 pooled). P2Rank uses no
sequence-conservation input, so this is independent sequence evidence supporting a
structure-derived feature.

**Two candidate pockets.** Pocket 3 of the 3D polymerase and pocket 3 of the 2C ATPase recurred
in all five AlphaFold models per species, formed three-species groups, held high conservation
(0.703–0.784 pooled) and high model confidence (mean pLDDT 88.2–98.8) — yet overlapped none of
the mapped experimental contacts used as comparators. They are proposed as candidate ligand-binding
sites requiring experimental testing.

As a retrospective control, the method recovered the known 3C protease inhibitor site:
16/26 mapped contacts in RV-A, 17/23 in RV-B, 11/20 in RV-C.

### Conservation along the genome

![Nucleotide conservation along each species reference genome](figures/fig2_genome_conservation.png)

Grey trace: per-column conservation (1 − H/2). Black: 101-nt centred window mean. Shading marks
the 5′ UTR, capsid (VP4–VP1) and replication (2A–3D) regions on each species' reference.

| Species | Genomes | Aligned columns | Retained | Invariant | Mean conservation |
|---------|--------:|----------------:|---------:|----------:|------------------:|
| RV-A    | 55      | 7,491           | 7,095    | 2,658     | 0.676             |
| RV-B    | 16      | 7,360           | 7,187    | 3,502     | 0.716             |
| RV-C    | 36      | 7,416           | 7,069    | 2,346     | 0.606             |

RV-B looks most conserved partly because it is the smallest sample. Rarefying RV-A and RV-C to
16 genomes (100 replicates, seed 469) narrowed the RV-B–RV-A gap from 0.040 to 0.019 but did not
close it, and RV-C stayed lowest under both schemes.

## Pipeline

```
NCBI Virus: 1,365 complete human-host genomes (835 RV-A, 143 RV-B, 387 RV-C)
   │  remove exact duplicates within species + one anomalously short RV-A record
   ▼  1,292 sequences
   │  one genome per eligible type / curated analytical group
   ▼  107 representatives (55 RV-A, 16 RV-B, 36 RV-C)
   │
   ├── MUSCLE 5.3 (Super5), per species ──► nucleotide conservation (1 − H/2, >50% gap columns masked)
   │                                          │
   │                                          ├─ 101-column sliding window  ──► Fig. 2
   │                                          ├─ jamovi 2.7.41: Mann–Whitney + rank-biserial r (Holm
   │                                          │   across species), Kruskal–Wallis + ε² , DSCF post-hoc
   │                                          └─ robustness: 100 half-subsets + rarefaction to n=16
   │
   ├── IQ-TREE 3.1.4 on the combined alignment (7,101 sites, 1,000 UFBoot + 1,000 SH-aLRT)
   │     └─ classification check: the three species groups were recovered
   │
   └── 11 mature peptides translated ──► MAFFT v7.490 (L-INS-i), per species + pooled
          │                                │
          │                                └─ per-residue conservation, 1 − H/log₂(20)
          │                                     └─ ChimeraX .defattr, each strain's own numbering
          │
          └── AlphaFold 3: 5 models × 11 proteins × 3 species references
                 ├─ SASA → relative solvent accessibility (Tien et al. scale, 1.40 Å probe)
                 └─ P2Rank 2.6-alpha pockets → RSA-stratified conservation comparison
```

## Repository layout

```
scripts/     the analysis code, in pipeline order (see scripts/README.md)
data/        accession lists and transferred gene-boundary tables
results/     per-residue conservation for all 11 mature proteins (pooled alignment)
figures/     Fig. 2, genome-wide conservation by species
docs/        methods notes and validation record
```

Raw genomes, alignments and AlphaFold model files are **not** included — they are large and fully
re-derivable. `data/*_accessions.txt` lists all 107 GenBank accessions so the exact dataset can be
rebuilt from NCBI Virus.

## Reproducing the analysis

```bash
conda env create -f environment.yml
conda activate rhinovirus-conservation

# 1. fetch the 107 genomes listed in data/, align per species with MUSCLE 5
#    (Cecilia Liang ran Phase 1 and the alignments)

# 2. per-column conservation
python3 scripts/step1_conservation.py RVA=RVA_aligned.fasta RVB=RVB_aligned.fasta RVC=RVC_aligned.fasta
python3 scripts/verify_numpy.py RVA_aligned.fasta        # validation, see below

# 3. gene boundaries, then the smoothed figure
python3 scripts/get_regions.py transfer --email you@example.com \
        --target LC699419.1 --taxid 147711 --out RVA_regions.tsv
python3 scripts/sliding_window.py \
        --species RV-A RVA_aligned.fasta RVA_ref.gb \
        --species RV-B RVB_aligned.fasta RVB_ref.gb \
        --species RV-C RVC_aligned.fasta RVC_ref.gb \
        --window 101 --out fig2

# 4. sampling robustness
python3 scripts/robustness_check.py --labels fig2_conservation_by_column.csv \
        --alignment RV-A=RVA_aligned.fasta --alignment RV-B=RVB_aligned.fasta \
        --alignment RV-C=RVC_aligned.fasta

# 5. proteins: extract, translate, align, score, colour
bash scripts/run_all_proteins.sh
python3 scripts/conservation_defattr.py --alignment 3C_all107_aln.faa \
        --reference RV-A=LC699419.1 --reference RV-B=KF958309.1 --reference RV-C=JF317015.1 \
        --prefix 3C --chain A
```

### How the conservation calculation was validated

The entropy and percent-identity code was checked two independent ways before any result was
trusted (`scripts/verify_numpy.py`):

- **Known-answer tests.** Hand-computable columns — `AAAAAAAA` → 0 bits, `AAAAGGGG` → 1,
  `AACCGGTT` → 2, `AAAACCGT` → 1.75 — reproduced exactly, not approximately. `AAAA----`
  confirms gaps are excluded from the percent-identity denominator.
- **Independent recomputation.** The per-column loop was re-implemented as a vectorised
  whole-matrix calculation and compared across all ~7,000 real columns. Maximum difference: 0.00e+00.

## Tools and methods used

**Languages & libraries** — Python 3 (NumPy, pandas, SciPy, Biopython, Matplotlib), Bash

**Bioinformatics** — MUSCLE 5.3, MAFFT v7.490, IQ-TREE 3.1.4, CD-HIT, AlphaFold 3,
P2Rank 2.6-alpha, ChimeraX, NCBI Entrez, GenBank annotation transfer

**Statistics** — Shannon entropy, Mann–Whitney U with rank-biserial effect size, Kruskal–Wallis
with ε², DSCF post-hoc, Holm correction, Spearman correlation, rarefaction and subsampling
(jamovi 2.7.41 and SciPy)

**Environment** — Linux genomics server over SSH, conda

## Limitations

- Sampling is uneven and database-biased: RV-A contributed 55 of 107 representatives. Rarefaction
  narrowed but did not remove the between-species differences.
- "Conserved" is not "druggable." Conservation can reflect structural or replicative constraint
  with no bearing on whether a small molecule can bind.
- AlphaFold predicts the shape of a single isolated chain — not the assembled capsid, not ligand
  binding, and not conformational change. Solvent-accessibility estimates depend on the model used.
- The two candidate pockets have **no experimental evidence** of ligand binding. The 3C recovery is
  retrospective: the best-overlapping prediction was chosen after the fact.
- 70 of 107 genomes failed the composition test in the combined alignment, which limits
  interpretation of branch support in the phylogeny.
- Raising the pocket-correspondence Jaccard cutoff from 0.50 to 0.70 cut the cross-species groups
  from ten to three.

## Authors and contributions

- **Farhan Hossain** — conservation calculation and validation, sliding-window analysis, regional
  statistics, robustness and rarefaction, protein extraction and per-residue scoring, structural
  mapping, pocket analysis.
- **Cecilia Liang** — genome retrieval, deduplication and representative selection (Phase 1),
  per-species MUSCLE alignments, experimental comparator curation.

Shared with permission. Submitted for BIOL 469, University of Waterloo, Fall 2026.

## References

Key comparators and tools are cited in the full report. The central prior work is
Palmenberg et al. (2009), *Science* 324:55–59, [doi:10.1126/science.1165557](https://doi.org/10.1126/science.1165557),
which first sequenced and analysed all known human rhinovirus genomes.

## License

Code is released under the MIT License (`LICENSE`). The figures, report text and poster remain
the authors' own work; please cite rather than reuse directly.
