#!/bin/bash
#SBATCH --job-name=plink
#SBATCH --partition=YOUR_PARTITION
#SBATCH --mem=10G

# Activate conda environment
if command -v conda &>/dev/null; then
  source "$(conda info --base)/etc/profile.d/conda.sh"
  if conda env list | grep -q "gwasphere"; then
    conda activate gwasphere
    echo "[run.sh] Conda env: gwasphere"
  else
    echo "[run.sh] WARNING: gwasphere env not found. Run: conda env create -f environment.yml"
  fi
fi

mkdir -p plink/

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
