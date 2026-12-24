#!/usr/bin/env bash
# Simulate data, run the GWAS, clean its results and run the tests.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 example/simulate.py --out example/data
bash scripts/run_gwas.sh example/config.sh

# Convert REGENIE columns to the names qc_sumstats.R expects.
res=example/results/results
gzip -dc $res/case.regenie.gz | awk 'BEGIN{OFS="\t"} NR==1{
  for(i=1;i<=NF;i++) k[$i]=i
  print "chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","p_value"; next}
  {print $k["CHROM"],$k["GENPOS"],$k["ALLELE1"],$k["ALLELE0"],$k["BETA"],$k["SE"],$k["A1FREQ"],10^(-$k["LOG10P"])}' > $res/sumstats.tsv
{ printf 'chromosome\tbase_pair_location\tref\talt\n'; cat example/data/chr*.bim | awk 'BEGIN{OFS="\t"}{print $1,$4,$6,$5}'; } > $res/reference.tsv
Rscript scripts/qc_sumstats.R $res/sumstats.tsv $res/reference.tsv $res/case

Rscript tests/test_qc_sumstats.R
python3 -m pytest -q tests
