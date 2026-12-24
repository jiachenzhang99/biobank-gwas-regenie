"""Manhattan and QQ plots from a REGENIE result file."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

source, out = Path(sys.argv[1]), Path(sys.argv[2])
data = pd.read_csv(source, sep=r"\s+", usecols=["CHROM", "GENPOS", "LOG10P", "CHISQ"]).dropna()
lambda_gc = data["CHISQ"].median() / 0.4549364231  # median of a 1-df chi-square

# Draw every point above 5 and a fixed 1-in-20 sample of the rest in large files.
shown = data if len(data) < 200_000 else pd.concat([data[data["LOG10P"] >= 5], data[data["LOG10P"] < 5].iloc[::20]])
shown = shown.sort_values(["CHROM", "GENPOS"])
offset = data.groupby("CHROM")["GENPOS"].max().cumsum().shift(fill_value=0)
x = shown["GENPOS"] + shown["CHROM"].map(offset)
fig, ax = plt.subplots(figsize=(9, 3.4))
ax.scatter(x, shown["LOG10P"], s=7, c=np.where(shown["CHROM"] % 2, "#33638d", "#8aa9c4"), linewidths=0)
ax.axhline(-np.log10(5e-8), color="#b03a2e", lw=0.9, ls="--")
middle = data.groupby("CHROM")["GENPOS"].max() / 2 + offset
ax.set_xticks(middle, [str(c) if c <= 12 or c % 2 == 0 else "" for c in middle.index])
ax.set(xlabel="Chromosome", ylabel=r"$-\log_{10}(P)$", ylim=(0, None))
ax.margins(x=0.01)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(out / "manhattan.png", dpi=160)

observed = np.sort(data["LOG10P"].to_numpy())[::-1]
expected = -np.log10((np.arange(1, len(observed) + 1) - 0.5) / len(observed))
fig, ax = plt.subplots(figsize=(3.6, 3.6))
ax.plot([0, expected[0]], [0, expected[0]], color="#777777", lw=0.9)
ax.scatter(expected, observed, s=7, color="#33638d", linewidths=0)
ax.set(xlabel=r"Expected $-\log_{10}(P)$", ylabel=r"Observed $-\log_{10}(P)$")
ax.set_title(rf"$\lambda_{{GC}}$ = {lambda_gc:.3f}", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(out / "qq.png", dpi=160)
print(f"lambda GC {lambda_gc:.3f}")
