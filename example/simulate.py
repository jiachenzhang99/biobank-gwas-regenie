"""Simulate a small case-control cohort in PLINK format. No real participants.

Writes chr1-22 BED/BIM/FAM files with linkage disequilibrium inside 20-variant
blocks, two ancestry groups, some full-sibling pairs and a few causal variants.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

BLOCK = 20
ALLELES = np.array([("A", "G"), ("C", "T"), ("A", "C"), ("G", "T"), ("A", "T"), ("C", "G")])


def write_bed(path, dosage):
    """dosage: variants x samples, counts of the BIM's first allele, -1 for missing."""
    code = np.array([0b11, 0b10, 0b00, 0b01], dtype=np.uint8)[dosage]
    pad = -code.shape[1] % 4
    code = np.pad(code, ((0, 0), (0, pad)))
    packed = code[:, 0::4] | code[:, 1::4] << 2 | code[:, 2::4] << 4 | code[:, 3::4] << 6
    with open(path, "wb") as handle:
        handle.write(bytes([0x6C, 0x1B, 0x01]))
        handle.write(packed.astype(np.uint8).tobytes())


def simulate(out, n=2400, variants=400, sib_pairs=60, seed=7):
    rng = np.random.default_rng(seed)
    out.mkdir(parents=True, exist_ok=True)
    group = (rng.random(n) < 0.35).astype(int)
    left, right = np.arange(sib_pairs), np.arange(sib_pairs, 2 * sib_pairs)
    group[right] = group[left]
    iid = np.array([f"SIM{i:05d}" for i in range(n)])
    liability = np.zeros(n)
    truth = []

    for chrom in range(1, 23):
        freq = rng.uniform(0.03, 0.5, variants)
        freq[rng.random(variants) < 0.05] = 0.002  # removed by the MAF filter
        shifted = np.clip(freq + rng.normal(0, 0.05, variants), 0.002, 0.6)
        cut = np.stack([freq, shifted])
        haplotypes = []
        for _ in range(2):
            z = rng.normal(size=(variants, n)).astype(np.float32)
            for j in range(variants):
                if j % BLOCK:
                    z[j] = 0.9 * z[j - 1] + np.sqrt(1 - 0.81) * z[j]
            # Siblings share each block of each haplotype with probability 0.5.
            share = np.repeat(rng.random((variants // BLOCK + 1, sib_pairs)) < 0.5, BLOCK, 0)[:variants]
            z[:, right] = np.where(share, z[:, left], z[:, right])
            uniform = np.argsort(np.argsort(z, axis=1), axis=1) / n
            haplotypes.append(uniform < cut[group].T)
        dosage = (haplotypes[0].astype(np.int8) + haplotypes[1])

        if chrom in (2, 9, 17):
            common = np.flatnonzero((freq > 0.2) & (freq < 0.45))
            causal = int(rng.choice(common))
            liability += 0.50 * (dosage[causal] - dosage[causal].mean())
            truth.append((chrom, causal))

        missing = rng.random(dosage.shape) < 0.002
        missing[rng.random(variants) < 0.02] |= rng.random(n) < 0.08  # removed by --geno
        dosage[missing] = -1
        position = np.sort(rng.choice(np.arange(1_000_000, 60_000_000, 50), variants, replace=False))
        pair = ALLELES[rng.integers(0, len(ALLELES), variants)]
        ids = [f"chr{chrom}:{p}:{a}:{b}" for p, (a, b) in zip(position, pair)]
        write_bed(out / f"chr{chrom}.bed", dosage)
        pd.DataFrame({"c": chrom, "id": ids, "cm": 0, "bp": position, "a1": pair[:, 0], "a2": pair[:, 1]}
                     ).to_csv(out / f"chr{chrom}.bim", sep="\t", header=False, index=False)
        pd.DataFrame({"f": 0, "i": iid, "p": 0, "m": 0, "s": 0, "y": -9}
                     ).to_csv(out / f"chr{chrom}.fam", sep="\t", header=False, index=False)
        if truth and truth[-1][0] == chrom:
            truth[-1] = (chrom, position[truth[-1][1]], ids[truth[-1][1]])

    age, sex = rng.normal(55, 12, n), rng.integers(0, 2, n)
    liability += 0.03 * (age - 55) + 0.2 * group + rng.logistic(size=n)
    case = (liability > np.quantile(liability, 0.72)).astype(int)
    pcs = rng.normal(size=(n, 10))
    pcs[:, 0] += 4 * group
    people = pd.DataFrame({"IID": iid, "case": case, "age": age.round(1), "sex": sex})
    for k in range(10):
        people[f"PC{k + 1}"] = pcs[:, k].round(4)
    people.to_csv(out / "people.tsv", sep="\t", index=False)
    pd.DataFrame({"id1": iid[left], "id2": iid[right], "kinship": 0.25}).to_csv(out / "kinship.tsv", sep="\t", index=False)
    pd.DataFrame(truth, columns=["chrom", "pos", "id"]).to_csv(out / "causal.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    simulate(args.out, seed=args.seed)
