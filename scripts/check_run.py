"""Check that no variants or samples were lost between steps, then save a manifest."""
import gzip
import json
import sys
from pathlib import Path

import pandas as pd

out = Path(sys.argv[1])
prepared = {c: int((out / f"geno/chr{c}.done").read_text()) for c in range(1, 23)}
tested = {c: int((out / f"step2/chr{c}.done").read_text()) for c in range(1, 23)}
if prepared != tested:
    bad = [c for c in prepared if prepared[c] != tested[c]]
    raise SystemExit(f"Step 2 variant counts differ from preprocessing on chromosomes {bad}")
with gzip.open(out / "results/case.regenie.gz", "rt") as handle:
    rows = sum(1 for _ in handle) - 1
if rows != sum(tested.values()):
    raise SystemExit(f"Combined file has {rows} rows, expected {sum(tested.values())}")
pheno = pd.read_csv(out / "cohort/pheno.tsv", sep="\t")
result = pd.read_csv(out / "results/case.regenie.gz", sep=r"\s+")
if result["N"].max() > len(pheno):
    raise SystemExit("REGENIE used more samples than the cohort contains.")
failed = int((result["EXTRA"].astype(str) == "TEST_FAIL").sum())
manifest = {
    "cases": int((pheno["case"] == 1).sum()), "controls": int((pheno["case"] == 0).sum()),
    "step1_markers": sum(1 for _ in open(out / "step1/markers.bim")),
    "variants_tested": rows, "failed_tests": failed,
}
(out / "results/manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(json.dumps(manifest))
