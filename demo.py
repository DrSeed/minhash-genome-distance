"""Sketch simulated genomes at known divergence and check what MinHash
recovers. Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from minhash import (random_genome, mutate, sketch, jaccard, mash_distance,
                     exact_jaccard)

SEED = 23
K = 21
GENOME = 100_000
DIVERGENCES = [0.001, 0.005, 0.01, 0.02, 0.05, 0.10]
SKETCH_SIZES = [100, 500, 1000, 5000, 20000]
N_REPS = 5


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    reference = random_genome(rng, GENOME)
    rows = []
    for d in DIVERGENCES:
        for rep in range(N_REPS):
            other = mutate(rng, reference, d)
            truth = exact_jaccard(reference, other, K)
            for s in SKETCH_SIZES:
                j = jaccard(sketch(reference, K, s), sketch(other, K, s))
                rows.append(dict(true_divergence=d, rep=rep, sketch_size=s,
                                 exact_jaccard=truth, sketch_jaccard=j,
                                 true_mash=mash_distance(truth, K),
                                 est_mash=mash_distance(j, K)))
    df = pd.DataFrame(rows)
    df["abs_error"] = (df.est_mash - df.true_mash).abs()

    summary = (df.groupby(["sketch_size", "true_divergence"], as_index=False)
                 .agg(exact_jaccard=("exact_jaccard", "mean"),
                      mean_est_mash=("est_mash", "mean"),
                      mean_true_mash=("true_mash", "mean"),
                      mean_abs_error=("abs_error", "mean"))
                 .sort_values(["sketch_size", "true_divergence"]))

    # A small panel of genomes: one ancestor, three "species" 4% apart, two
    # strains each 0.5% from their species' base.
    ancestor = random_genome(rng, GENOME)
    labels, genomes = [], []
    for sp in range(3):
        base = mutate(rng, ancestor, 0.04)
        for strain in range(2):
            labels.append(f"sp{sp + 1}.{strain + 1}")
            genomes.append(mutate(rng, base, 0.005))
    sketches = [sketch(g, K, 1000) for g in genomes]
    n = len(genomes)
    dmat = np.zeros((n, n))
    for i in range(n):
        for j_ in range(i + 1, n):
            dij = mash_distance(jaccard(sketches[i], sketches[j_]), K)
            dmat[i, j_] = dmat[j_, i] = dij

    pd.concat([
        summary.assign(table="accuracy"),
        pd.DataFrame(dmat, index=labels, columns=labels)
          .reset_index(names="genome").assign(table="distance_matrix"),
    ], ignore_index=True).to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))

    ax = axes[0]
    for s in SKETCH_SIZES:
        sub = summary[summary.sketch_size == s]
        ax.plot(sub.mean_true_mash, sub.mean_est_mash, "o-", ms=4, label=f"s = {s}")
    lim = [0, summary.mean_true_mash.max() * 1.1]
    ax.plot(lim, lim, "k--", lw=1, label="truth")
    ax.set_xlabel("Mash distance from the full k-mer sets")
    ax.set_ylabel("Mash distance from the sketch")
    ax.set_title("Sketches track the full sets")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    err = df.groupby("sketch_size", as_index=False).abs_error.mean()
    ax.loglog(err.sketch_size, err.abs_error, "o-", label="observed")
    ref = err.abs_error.iloc[0] * np.sqrt(err.sketch_size.iloc[0] / err.sketch_size)
    ax.loglog(err.sketch_size, ref, "k--", lw=1, label=r"$1/\sqrt{s}$")
    ax.set_xlabel("Sketch size s")
    ax.set_ylabel("Mean |error| in Mash distance")
    ax.set_title(r"Error falls roughly as $1/\sqrt{s}$")
    ax.legend()
    ax.grid(alpha=0.3, which="both")

    ax = axes[2]
    im = ax.imshow(dmat, cmap="viridis")
    ax.set_xticks(range(n), labels, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(n), labels, fontsize=8)
    ax.set_title("Mash distances, 3 species x 2 strains")
    fig.colorbar(im, ax=ax, label="Mash distance")

    fig.suptitle("MinHash: a 1,000-number summary of a genome", fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(summary.to_string(index=False, float_format=lambda v: f"{v:.5f}"))
    print("\nwithin-species distances:",
          np.round([dmat[0, 1], dmat[2, 3], dmat[4, 5]], 4))
    off = dmat[np.triu_indices(n, 1)]
    between = sorted(set(np.round(off, 4)) - set(np.round([dmat[0, 1], dmat[2, 3], dmat[4, 5]], 4)))
    print("between-species distances:", between)
    full = sketch(reference, K, 10 ** 9)
    print(f"\nsketch at s=1000: {sketch(reference, K, 1000).nbytes:,} bytes; "
          f"all {len(full):,} distinct k-mer hashes: {full.nbytes:,} bytes "
          f"({full.nbytes / 8000:.0f}x larger)")


if __name__ == "__main__":
    main()
