for spec in "RVA:LC699419.1" "RVB:KF958309.1" "RVC:JF317015.1"; do
  tag=${spec%%:*}; ref=${spec##*:}
  for prot in VP1 3C 3D; do
    read start end < <(awk -v p="$prot" '$1==p {print $2, $3}' ${tag}_regions.tsv)
    echo "=== $tag $prot  $start-$end ==="
    python3 extract_protein_regions.py \
      --alignment ${tag}_aligned.fasta --reference $ref \
      --name $prot --start $start --end $end --out ${tag}_${prot}.faa
  done
done

for prot in VP1 3C 3D; do
  cat RVA_${prot}.faa RVB_${prot}.faa RVC_${prot}.faa > ${prot}_all107.faa
  echo "$prot: $(grep -c '>' ${prot}_all107.faa) sequences"
done
