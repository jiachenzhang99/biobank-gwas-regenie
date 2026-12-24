# Biobank GWAS with REGENIE

A case-control GWAS pipeline and a summary-statistic QC script. I use these steps for cancer GWAS in the All of Us Research Program. This version runs on any PLINK files and comes with simulated data, so you can try it without access to a biobank.

![Manhattan plot from the simulated example](docs/manhattan.png)

## Try it

You need [REGENIE v4.0](https://github.com/rgcgithub/regenie/releases/tag/v4.0) and conda, on Linux.

```bash
conda env create -f environment.yml
conda activate biobank-gwas
export REGENIE=/path/to/regenie
bash example/run_example.sh
```

It takes under a minute. The example simulates 2,400 people and 8,800 variants with three causal variants, runs the GWAS, cleans the results and runs the tests.

## What it does

| Step | Script | Details |
|---|---|---|
| Choose the cohort | `build_cohort.py` | Drops incomplete records and relatives. Controls are removed before cases. |
| Prepare genotypes | `run_gwas.sh` | MAF ≥ 1%, missingness ≤ 2%. Step 1 variants are common, LD-pruned and outside the MHC. |
| REGENIE Step 1 | `run_gwas.sh` | Whole-genome ridge regression with leave-one-chromosome-out predictions |
| REGENIE Step 2 | `run_gwas.sh` | One job per chromosome, with approximate Firth correction for P < 0.01 |
| Check the run | `check_run.py` | Sample IDs and variant counts must match between steps, or the run stops |
| Plot | `plot_gwas.py` | Manhattan and QQ plots with lambda GC |
| Clean summary statistics | `qc_sumstats.R` | See below |

Finished chromosomes are skipped, so you can rerun the same command after a failure.

## Summary-statistic QC

`qc_sumstats.R` works on results from any GWAS. It removes these variants and logs how many each step dropped:

- Sex chromosomes and variants that aren't single-base changes
- Missing values, invalid P values, and |beta| > 3
- INFO < 0.3 and MAF < 1%
- A/T and C/G variants with MAF > 40%, where the strand can't be told from frequency
- Variants missing from the reference, and duplicates

It then aligns every effect to the reference panel's alternate allele, fixing swapped alleles and strand flips. The GWAS and the reference must already be on the same genome build.

## Use your own data

Copy `example/config.sh` and edit it. You need:

- `chr1` to `chr22` BED/BIM/FAM files on GRCh38, with FID set to 0
- A table with `IID`, `case` (0 or 1) and covariates, all numeric
- A table of related pairs: `id1`, `id2`, `kinship`

Remove `MIN_STEP1` from the config. Real data should give 100,000 to 1,000,000 Step 1 variants, and the run stops outside that range.

## Limits

- Binary traits and autosomes only
- The example shows that the pipeline runs and finds planted signals. It isn't a power or calibration study.
- No participant data or biobank results are included here.
