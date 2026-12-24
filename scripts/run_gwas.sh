#!/usr/bin/env bash
# Whole-genome regression GWAS for one binary trait, chromosomes 1-22.
# Usage: scripts/run_gwas.sh config.sh
# Finished steps are skipped, so rerun the same command after a failure.
set -euo pipefail
source "$1"
here="$(cd "$(dirname "$0")" && pwd)"
: "${GENO:?}" "${PEOPLE:?}" "${KINSHIP:?}" "${OUT:?}" "${REGENIE:?}" "${COVARIATES:?}"
PLINK2="${PLINK2:-plink2}"; THREADS="${THREADS:-4}"; JOBS="${JOBS:-2}"; MEMORY="${MEMORY:-8000}"
MIN_STEP1="${MIN_STEP1:-100000}"; MAX_STEP1="${MAX_STEP1:-1000000}"
mkdir -p "$OUT"/{cohort,geno,step1,step2,results}
export GENO OUT PLINK2 THREADS MEMORY REGENIE COVARIATES

[[ -s $OUT/cohort/cohort.keep ]] || python3 "$here/build_cohort.py" --people "$PEOPLE" \
  --kinship "$KINSHIP" --covariates "$COVARIATES" --out "$OUT/cohort"
awk '{print $2}' "$OUT/cohort/cohort.keep" | sort > "$OUT/cohort/ids.txt"

prepare() {
  set -euo pipefail
  local c=$1 g=$OUT/geno
  [[ -s $g/chr$c.done ]] && return
  # Step 1 uses common, well-called, LD-pruned variants outside the extended MHC
  # (GRCh38), because its long-range LD can distort the ridge fit.
  local mhc=()
  if [[ $c == 6 ]]; then
    printf '6\t25000000\t35000000\tMHC\n' > "$g/mhc.range"
    mhc=(--exclude range "$g/mhc.range")
  fi
  "$PLINK2" --bfile "$GENO/chr$c" --keep "$OUT/cohort/cohort.keep" --maf 0.01 --geno 0.02 \
    --make-pgen --threads "$THREADS" --memory "$MEMORY" --out "$g/chr$c.cohort" > /dev/null
  "$PLINK2" --pfile "$g/chr$c.cohort" --maf 0.05 --hwe 1e-12 midp keep-fewhet \
    "${mhc[@]}" --indep-pairwise 1000kb 1 0.2 \
    --threads "$THREADS" --memory "$MEMORY" --out "$g/chr$c.ld" > /dev/null
  "$PLINK2" --pfile "$g/chr$c.cohort" --extract "$g/chr$c.ld.prune.in" --make-bed \
    --threads "$THREADS" --memory "$MEMORY" --out "$g/chr$c.step1" > /dev/null
  # Step 2 keeps every variant that passed the frequency and call-rate filters.
  "$PLINK2" --pfile "$g/chr$c.cohort" --make-bed \
    --threads "$THREADS" --memory "$MEMORY" --out "$g/chr$c.step2" > /dev/null
  wc -l < "$g/chr$c.step2.bim" > "$g/chr$c.done"
}
export -f prepare
echo "Preparing genotypes"
seq 1 22 | xargs -P "$JOBS" -I{} bash -c 'prepare {}'

check_samples() {  # Genotype sample IDs must match the cohort exactly.
  awk '{print $2}' "$1" | sort | cmp -s - "$OUT/cohort/ids.txt" || { echo "Sample IDs differ: $1" >&2; exit 2; }
}
if [[ ! -s $OUT/step1/markers.bed ]]; then
  seq 1 22 | sed "s#.*#$OUT/geno/chr&.step1#" > "$OUT/step1/merge.list"
  "$PLINK2" --pmerge-list "$OUT/step1/merge.list" bfile --make-pgen --threads "$THREADS" \
    --memory "$MEMORY" --out "$OUT/step1/merged" > /dev/null
  "$PLINK2" --pfile "$OUT/step1/merged" --make-bed --threads "$THREADS" \
    --memory "$MEMORY" --out "$OUT/step1/markers" > /dev/null
fi
check_samples "$OUT/step1/markers.fam"
markers=$(wc -l < "$OUT/step1/markers.bim")
[[ -z $(cut -f2 "$OUT/step1/markers.bim" | sort | uniq -d) ]] || { echo "Duplicate Step 1 variant IDs" >&2; exit 2; }
(( markers >= MIN_STEP1 && markers <= MAX_STEP1 )) || { echo "Step 1 has $markers markers, outside $MIN_STEP1-$MAX_STEP1" >&2; exit 2; }

echo "REGENIE Step 1 with $markers markers"
[[ -s $OUT/step1/model_pred.list ]] || "$REGENIE" --step 1 --bed "$OUT/step1/markers" \
  --phenoFile "$OUT/cohort/pheno.tsv" --phenoCol case --covarFile "$OUT/cohort/covar.tsv" \
  --covarColList "$COVARIATES" --bt --bsize 1000 --threads "$THREADS" --gz --out "$OUT/step1/model" > /dev/null

test_chromosome() {
  set -euo pipefail
  local c=$1
  [[ -s $OUT/step2/chr$c.done ]] && return
  awk '{print $2}' "$OUT/geno/chr$c.step2.fam" | sort | cmp -s - "$OUT/cohort/ids.txt" \
    || { echo "Sample IDs differ on chromosome $c" >&2; exit 2; }
  "$REGENIE" --step 2 --bed "$OUT/geno/chr$c.step2" --phenoFile "$OUT/cohort/pheno.tsv" --phenoCol case \
    --covarFile "$OUT/cohort/covar.tsv" --covarColList "$COVARIATES" --bt --firth --approx --pThresh 0.01 \
    --firth-se --af-cc --pred "$OUT/step1/model_pred.list" --bsize 400 --threads "$THREADS" --gz \
    --out "$OUT/step2/chr$c" > /dev/null
  echo $(( $(gzip -dc "$OUT/step2/chr${c}_case.regenie.gz" | wc -l) - 1 )) > "$OUT/step2/chr$c.done"
}
export -f test_chromosome
echo "REGENIE Step 2"
seq 1 22 | xargs -P "$JOBS" -I{} bash -c 'test_chromosome {}'

{ gzip -dc "$OUT/step2/chr1_case.regenie.gz"
  for c in $(seq 2 22); do gzip -dc "$OUT/step2/chr${c}_case.regenie.gz" | tail -n +2; done
} | gzip > "$OUT/results/case.regenie.gz"

python3 "$here/check_run.py" "$OUT"
python3 "$here/plot_gwas.py" "$OUT/results/case.regenie.gz" "$OUT/results"
