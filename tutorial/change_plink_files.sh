#!/bin/bash
#SBATCH --job-name=plink
#SBATCH --partition=computational
#SBATCH --mem=6G

for chr in $(seq 1 22); do
  plink2 --vcf vcf/syn_rel1_chr-${chr}.vcf.gz \
    --make-bed \
    --double-id \
    --out plink/syn_rel1_chr${chr}
done

for chr in $(seq 2 22); do
  echo "plink/syn_rel1_chr${chr}"
done > merge_list.txt

plink --bfile plink/syn_rel1_chr1 \
      --merge-list merge_list.txt \
      --make-bed \
      --out plink/syn_rel1_all
