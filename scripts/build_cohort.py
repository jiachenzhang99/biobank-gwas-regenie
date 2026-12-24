"""Choose unrelated cases and controls and write REGENIE inputs.

Relatives are removed in an order that protects cases: controls related to a
case go first, then control-control pairs, then case-case pairs. Anyone whose
relatives were all removed is put back.
"""
import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd


def drop_highest_degree(edges):
    """Remove the person with the most remaining relatives until no pair is left."""
    neighbours = defaultdict(set)
    for a, b in edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    removed = set()
    while neighbours:
        most = max(len(v) for v in neighbours.values())
        person = min(k for k, v in neighbours.items() if len(v) == most)
        for other in neighbours.pop(person):
            neighbours[other].discard(person)
            if not neighbours[other]:
                del neighbours[other]
        removed.add(person)
    return removed


def prune_related(cases, controls, pairs):
    """Return the IDs to keep. pairs is an iterable of (id1, id2)."""
    cases, controls = set(cases), set(controls)
    everyone = cases | controls
    edges = {tuple(sorted(p)) for p in pairs if p[0] != p[1] and p[0] in everyone and p[1] in everyone}
    removed = {b if a in cases else a for a, b in edges if (a in cases) != (b in cases)}

    def active():
        return {e for e in edges if e[0] not in removed and e[1] not in removed}

    removed |= drop_highest_degree({e for e in active() if e[0] in controls and e[1] in controls})
    removed |= drop_highest_degree({e for e in active() if e[0] in cases and e[1] in cases})

    relatives = defaultdict(set)
    for a, b in edges:
        relatives[a].add(b)
        relatives[b].add(a)
    keep = everyone - removed
    for person in sorted(removed & cases) + sorted(removed & controls):
        if not relatives[person] & keep:
            keep.add(person)
    if any(a in keep and b in keep for a, b in edges):
        raise RuntimeError("A related pair is still in the cohort.")
    return keep


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--people", required=True, help="TSV with IID, case (0/1) and covariates")
    parser.add_argument("--kinship", required=True, help="TSV with id1, id2, kinship")
    parser.add_argument("--covariates", required=True, help="comma-separated column names")
    parser.add_argument("--max-kinship", type=float, default=0.1)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    covariates = args.covariates.split(",")
    people = pd.read_csv(args.people, sep="\t", dtype={"IID": str})
    if people["IID"].duplicated().any():
        raise ValueError("IID must be unique.")
    complete = people.dropna(subset=["case", *covariates])
    complete = complete[complete["case"].isin([0, 1])].copy()
    pairs = pd.read_csv(args.kinship, sep="\t", dtype={"id1": str, "id2": str})
    pairs = pairs[pairs["kinship"] > args.max_kinship]
    keep = prune_related(complete.loc[complete["case"] == 1, "IID"],
                         complete.loc[complete["case"] == 0, "IID"],
                         zip(pairs["id1"], pairs["id2"]))
    final = complete[complete["IID"].isin(keep)].copy()
    final["case"] = final["case"].astype(int)
    final.insert(0, "FID", 0)

    args.out.mkdir(parents=True, exist_ok=True)
    final[["FID", "IID"]].to_csv(args.out / "cohort.keep", sep="\t", header=False, index=False)
    final[["FID", "IID", "case"]].to_csv(args.out / "pheno.tsv", sep="\t", index=False)
    final[["FID", "IID", *covariates]].to_csv(args.out / "covar.tsv", sep="\t", index=False)
    flow = pd.DataFrame({
        "step": ["input", "complete phenotype and covariates", "unrelated"],
        "cases": [int((d["case"] == 1).sum()) for d in (people, complete, final)],
        "controls": [int((d["case"] == 0).sum()) for d in (people, complete, final)],
    })
    flow.to_csv(args.out / "cohort_flow.tsv", sep="\t", index=False)
    print(flow.to_string(index=False))


if __name__ == "__main__":
    main()
