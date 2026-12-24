# Settings for the simulated example. Copy and edit for real data.
GENO=example/data            # folder with chr1..chr22 .bed/.bim/.fam
PEOPLE=example/data/people.tsv
KINSHIP=example/data/kinship.tsv
OUT=example/results
REGENIE="${REGENIE:-regenie}"
COVARIATES=age,sex,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10
THREADS=2 JOBS=1
MIN_STEP1=1000               # delete this line for real data (default 100,000)
