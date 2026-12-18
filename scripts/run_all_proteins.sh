#!/usr/bin/env bash
# Extract, combine and align all 11 mature peptides across all three species.
# Run from ~/PRJ469 with: bash run_all_proteins.sh
set -euo pipefail

# Protein names come from the regions file itself, so this stays correct if you
# ever regenerate the boundaries. NF==3 skips the "5' UTR" / "3' UTR" rows,
# which have a space in the name and cannot be translated anyway.
PROTS=$(awk 'NF==3 && $1 !~ /UTR/ {print $1}' RVA_regions.tsv)
echo "Proteins: $(echo $PROTS | tr '\n' ' ')"
echo

# ---- 1. extract + translate, per species ---------------------------------
for spec in "RVA:LC699419.1" "RVB:KF958309.1" "RVC:JF317015.1"; do
  tag=${spec%%:*}
  ref=${spec##*:}
  for prot in $PROTS; do
    coords=$(awk -v p="$prot" '$1==p {print $2, $3}' ${tag}_regions.tsv)
    if [ -z "$coords" ]; then
      echo "!! $prot not found in ${tag}_regions.tsv -- skipping" >&2
      continue
    fi
    read start end <<< "$coords"
    echo "=== $tag $prot  $start-$end ==="
    python3 extract_protein_regions.py \
      --alignment ${tag}_aligned.fasta --reference "$ref" \
      --name "$prot" --start "$start" --end "$end" --out ${tag}_${prot}.faa
  done
done

# ---- 2. combine across species and align ---------------------------------
echo
echo "=== combining and aligning ==="
printf "%-5s %7s %9s %9s\n" protein seqs aa_range columns
for prot in $PROTS; do
  cat RVA_${prot}.faa RVB_${prot}.faa RVC_${prot}.faa > ${prot}_all107.faa
  mafft --auto --quiet ${prot}_all107.faa > ${prot}_all107_aln.faa 2>/dev/null
  python3 - "$prot" <<'PY'
import sys
from Bio import SeqIO
p = sys.argv[1]
raw = [len(r.seq) for r in SeqIO.parse(f"{p}_all107.faa", "fasta")]
aln = list(SeqIO.parse(f"{p}_all107_aln.faa", "fasta"))
print(f"{p:<5} {len(raw):7d} {min(raw):4d}-{max(raw):<4d} {len(aln[0].seq):9d}")
PY
done

echo
echo "Columns much wider than the longest sequence means a gappy alignment --"
echo "expected for VP1 (RV-C is shorter), worth a look anywhere else."
