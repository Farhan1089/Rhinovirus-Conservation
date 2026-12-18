# Data

## What's here

| File | Contents |
|---|---|
| `RVA_accessions.txt` | 55 GenBank accessions — the RV-A representatives |
| `RVB_accessions.txt` | 16 GenBank accessions — the RV-B representatives |
| `RVC_accessions.txt` | 36 GenBank accessions — the RV-C representatives |
| `regions/RV*_regions.tsv` | Mature-peptide boundaries on each species reference, transferred from an annotated RefSeq polyprotein by `scripts/get_regions.py` |

The region tables are 1-based inclusive nucleotide coordinates in the **ungapped** reference, with
the donor accession recorded in a comment line. References: LC699419.1 (RV-A), KF958309.1 (RV-B),
JF317015.1 (RV-C).

## What's not here, and why

Raw genomes (1,365 downloaded, 1,292 after filtering), the per-species MUSCLE alignments, the
protein alignments and the AlphaFold model files are not in this repository. They are large, they
are all re-derivable from the accession lists plus the scripts, and the AlphaFold Server outputs
carry their own terms of use.

## Rebuilding the dataset

The 107 representatives came from NCBI Virus, filtered to complete genomes with a human host, then:

1. exact duplicates removed within each species, along with one anomalously short RV-A record
   (1,365 → 1,292);
2. one genome retained per eligible type or curated analytical group, preferring complete records
   with few ambiguous bases and a length close to the species median (1,292 → 107).

To re-fetch, pass the accession lists to NCBI Batch Entrez or Entrez Direct:

```bash
epost -db nuccore -input RVA_accessions.txt -format acc \
  | efetch -format fasta > RVA.fasta
```

Dataset retrieved December 2026. Public sequence databases change, so counts from a later download
may differ.
