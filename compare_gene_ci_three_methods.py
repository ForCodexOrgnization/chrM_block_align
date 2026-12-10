#!/usr/bin/env python3
"""Gene CI correlations: old, previous GenBank pad100, Bouchet v2 original and overlap mean.

Scores are joined per human position, using the same complete-case cohort
across all four methods for each rank and metric. Both Pearson and Spearman
are computed, with 10-rank line plots and detailed tables.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RANKS = ("kingdom", "phylum", "subphylum", "superclass", "class",
         "superorder", "order", "suborder", "infraorder", "parvorder")
METHODS = ("old", "genbank_pad100", "bouchet_v2_original", "bouchet_v2_mean")
LABELS = ("Old whole-chrM", "Previous GenBank pad100", "Bouchet v2", "Bouchet v2 (overlap mean)")
COLORS = ("#2878B5", "#9570B3", "#2E9C43", "#D66C2F")


def load_rank_csv(root, rank, metric, ci_subdir="conservation"):
    path = Path(root) / rank / ci_subdir / "conservation_ci.csv"
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing CI table for {rank}: {path}\n"
            "Use --previous-root to point at the previous GenBank pad100 results."
        )
    data = pd.read_csv(path, usecols=["Position", metric])
    pos = pd.to_numeric(data.Position, errors="raise").astype(int)
    if len(pos) != 16569 or pos.tolist() != list(range(1, 16570)):
        raise ValueError(f"{path}: expected ordered human positions 1..16569")
    ci = pd.to_numeric(data[metric], errors="coerce")
    if not ci.dropna().between(0, 100).all():
        raise ValueError(f"{path}: CI values outside [0,100]")
    return pd.Series(ci.to_numpy(float), index=pos.to_numpy(), name=rank)


def read_baseline(path):
    cols = ["POS"] + [f"{r}_{kind}" for r in RANKS for kind in ("ref_gene", "rot_ref")]
    raw = pd.read_csv(path, usecols=cols, low_memory=False)
    raw["POS"] = pd.to_numeric(raw.POS, errors="raise").astype(int)
    if not raw.POS.between(1, 16569).all():
        raise ValueError("Historical annotation has positions outside 1..16569")
    for c in cols[1:]:
        raw[c] = pd.to_numeric(raw[c], errors="coerce")
        if not raw[c].dropna().between(0, 100).all():
            raise ValueError(f"Invalid CI scale in {c}")
        conflicts = raw.groupby("POS")[c].nunique(dropna=True)
        if (conflicts > 1).any():
            print(f"[WARN] {c}: {(conflicts > 1).sum()} POS with multiple values; using median")
    return raw.groupby("POS", sort=True)[cols[1:]].median().reindex(range(1, 16570))


def correlation(x, y, method):
    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return float("nan")
    return float(x.corr(y, method=method))


def plot_summary(summary, stat, metric, out):
    fig, ax = plt.subplots(figsize=(14, 5.7))
    xs = np.arange(len(RANKS))
    for method, label, color in zip(METHODS, LABELS, COLORS):
        frame = summary[(summary.metric == metric) & (summary.method == method)]
        values = frame.set_index("rank").reindex(RANKS)[stat].to_numpy(float)
        ax.plot(xs, values, marker="o", ms=5, lw=2, label=label, color=color)
    ax.set_xticks(xs, RANKS, rotation=30, ha="right")
    ax.set_ylabel("Pearson r with gene CI" if stat == "pearson_r" else "Spearman rho with gene CI")
    ax.set_title(f"chrM CI vs gene CI — {metric}: old, GenBank pad100, Bouchet v2, Bouchet v2 mean")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=4, frameon=False)
    fig.tight_layout()
    stem = out / f"{metric}_{stat}_four_methods"
    for extension in ("png", "pdf"):
        fig.savefig(stem.with_suffix("." + extension), dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--annotation-csv", default="data/2026_10_10_mito_cons_anns_main.csv")
    ap.add_argument("--previous-root", default="block_results_genbank_mitos_v1/pad100",
                    help="Folder containing {rank}/conservation/conservation_ci.csv from prior GenBank pad100")
    ap.add_argument("--latest-root", default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100")
    ap.add_argument("--out-dir", default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/gene_ci_four_method_comparison")
    args = ap.parse_args()
    baseline = read_baseline(args.annotation_csv)
    output = Path(args.out_dir)
    output.mkdir(parents=True, exist_ok=True)
    records = []
    paired_records = []
    for metric in ("CI_MSA", "CI_callable"):
        for rank in RANKS:
            table = pd.DataFrame({
                "POS": np.arange(1, 16570),
                "gene_ci": baseline[f"{rank}_ref_gene"].to_numpy(float),
                "old": baseline[f"{rank}_rot_ref"].to_numpy(float),
                "genbank_pad100": load_rank_csv(args.previous_root, rank, metric).to_numpy(float),
                "bouchet_v2_original": load_rank_csv(args.latest_root, rank, metric, "conservation").to_numpy(float),
                "bouchet_v2_mean": load_rank_csv(args.latest_root, rank, metric, "overlap_aware_ci/mean").to_numpy(float),
            })
            # Shared cohort ensures methodological comparisons are not affected
            # by different missingness across methods.
            shared = table.replace([np.inf, -np.inf], np.nan).dropna(subset=["gene_ci", *METHODS]).copy()
            paired_records.append(shared.assign(rank=rank, metric=metric))
            for method in METHODS:
                x = shared["gene_ci"]
                y = shared[method]
                records.append({
                    "metric": metric, "rank": rank, "method": method,
                    "n_positions": len(shared),
                    "pearson_r": correlation(x, y, "pearson"),
                    "spearman_rho": correlation(x, y, "spearman"),
                    "mean_gene_ci": x.mean(), "mean_chrM_ci": y.mean(),
                })
            print(f"{metric:11s} {rank:12s}: shared n={len(shared):5d}")
    summary = pd.DataFrame(records)
    summary.to_csv(output / "correlation_summary.csv", index=False)
    pd.concat(paired_records, ignore_index=True).to_csv(output / "shared_position_scores.csv", index=False)
    for metric in ("CI_MSA", "CI_callable"):
        for stat in ("pearson_r", "spearman_rho"):
            plot_summary(summary, stat, metric, output)
    print(summary[["metric","rank","method","n_positions","pearson_r","spearman_rho"]].to_string(index=False))
    print(f"Saved: {output}")
    print("All four methods are compared on identical human positions per rank and metric.")


if __name__ == "__main__":
    main()
