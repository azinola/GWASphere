#!/usr/bin/env bash

paste -d ' ' \
  <(awk 'NR==1{print "FID IID Height"; next} {print $1"_"$1, $1"_"$1, $5}' syn_rel1_chr.pheno1) \
  <(awk 'NR==1{print "BMI"; next} {print $5}' syn_rel1_chr.pheno2) \
  <(awk 'NR==1{print "Triglyceride"; next} {print $5}' syn_rel1_chr.pheno5) \
  > phenotype.txt

