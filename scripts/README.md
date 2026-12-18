# Scripts

In pipeline order. Every script is standalone and self-documenting — run with `-h`, or read the
module docstring at the top.

## Phase 2 — nucleotide conservation

| Script | What it does |
|---|---|
| `step1_conservation.py` | Per-column Shannon entropy, conservation (1 − H/log₂4), percent identity and gap fraction for each species alignment. Writes `<SP>_column_conservation.csv`. |
| `verify_numpy.py` | Validation harness. Known-answer tests on hand-computable columns, plus an independent vectorised recomputation of entropy across every real column. Run this before trusting any output. |
| `get_regions.py` | Builds the gene-boundary table for a reference genome that has no `mat_peptide` annotation, by translating both polyproteins, aligning them globally (BLOSUM62) and transferring each cleavage site. `check` subcommand reports which representatives are already annotated. |
| `sliding_window.py` | Maps every alignment column onto reference coordinates, labels it by region, smooths with a centred window that skips masked columns, and draws the stacked per-species figure. Also writes the per-column table the stats step consumes. |
| `robustness_check.py` | Re-runs the full statistical comparison on 100 random half-subsets per species, then rarefies RV-A and RV-C to RV-B's 16 sequences (100 replicates each) to test whether RV-B's higher mean is a sample-size artefact. Reproduces the full-data jamovi numbers as a cross-check. |

## Phase 5 — protein-level conservation and structure

| Script | What it does |
|---|---|
| `find_coords.py` | Given a protein's amino acid sequence (e.g. straight out of an AlphaFold job request JSON), locates its nucleotide coordinates in the ungapped reference by three-frame translation and exact match. |
| `extract_protein_regions.py` | Slices one coding region out of a per-species nucleotide alignment and translates every strain, giving an unaligned protein FASTA ready for MAFFT. Slicing the alignment rather than each raw genome means only the reference needs `mat_peptide` annotation. |
| `run_extract.sh` | Wrapper for a single protein across the three species. |
| `run_all_proteins.sh` | Full sweep: extracts and translates all 11 mature peptides for all three species, concatenates to 107-sequence sets, aligns each with MAFFT `--auto`, and reports sequence counts and alignment widths so gappy alignments are obvious. |
| `conservation_defattr.py` | Per-column amino acid conservation (1 − H/log₂20) from an aligned protein FASTA, written out as one ChimeraX `.defattr` attribute file **per reference strain, in that strain's own residue numbering**. The per-reference remapping is what prevents silent off-by-one colouring when strains differ by an indel. |

## A note on the divisor

Nucleotide conservation uses 1 − H/log₂(4); amino acid conservation uses 1 − H/log₂(20). Using the
nucleotide divisor on protein columns produces negative values — a real trap when reusing Phase 2
code in Phase 5.

## Not included here

Phase 1 (retrieval, deduplication, representative selection) and Phase 6 (SASA/RSA calculation,
P2Rank pocket extraction, pocket recurrence and cross-species matching) were run interactively on
the lab server and in jamovi. The methods are documented in `docs/methods-notes.md` and in the
full report.
