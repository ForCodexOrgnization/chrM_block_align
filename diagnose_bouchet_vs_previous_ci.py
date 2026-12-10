#!/usr/bin/env python3
"""Diagnose differences between previous and Bouchet filtered-v2 chrM CI.

No MAFFT runs. Comparisons are by unique human-reference position and use
human GenBank to classify CDS, rRNA, tRNA and noncoding positions. Overlapping
gene features are reported for *each* gene in per-gene summaries; category
summaries assign a unique category by tRNA > rRNA > protein > non-coding.
Correlation cohorts are shared across previous, latest and Gene CI.

The previous pipeline version is always supplied explicitly, preventing an
accidental comparison to an unrelated GenBank/MITOS2 data release.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

RANKS = ("kingdom", "phylum", "class", "parvorder")
METRICS = ("CI_MSA", "CI_callable")
CATEGORIES = ("Protein", "rRNA", "tRNA", "Non-coding")


def human_features(genbank):
    from Bio import SeqIO
    record = SeqIO.read(genbank, "genbank")
    if len(record.seq) != 16569:
        raise ValueError("Human GenBank reference must be 16,569 bp")
    features = []
    for feat in record.features:
        if feat.type not in {"CDS", "tRNA", "rRNA"}:
            continue
        name = feat.qualifiers.get("gene", [None])[0]
        if not name:
            continue
        positions = sorted({int(p) + 1 for p in feat.location})
        features.append((name, {"CDS": "Protein", "rRNA": "rRNA",
                                "tRNA": "tRNA"}[feat.type], positions))
    if not features:
        raise ValueError("No CDS/tRNA/rRNA features in human GenBank")
    # One class per site for category summaries; independently count each
    # member gene in overlap-aware per-gene summaries.
    priority = {"Non-coding": 0, "Protein": 1, "rRNA": 2, "tRNA": 3}
    classes = np.full(16569, "Non-coding", dtype=object)
    for _name, category, positions in features:
        for pos in positions:
            if priority[category] > priority[classes[pos-1]]:
                classes[pos-1] = category
    return features, pd.Series(classes, index=range(1, 16570))


def load_ci(root, rank):
    path = Path(root) / rank / "conservation" / "conservation_ci.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing CI input: {path}")
    cols = ["Position", "Homo sapiens", "CI_MSA", "CI_callable",
            "n_species", "n_callable"]
    d = pd.read_csv(path, usecols=cols)
    pos = pd.to_numeric(d.Position, errors="raise").astype(int)
    if len(d) != 16569 or pos.tolist() != list(range(1, 16570)):
        raise ValueError(f"{path}: expected exactly ordered human positions 1..16569")
    for key in ("CI_MSA", "CI_callable", "n_species", "n_callable"):
        d[key] = pd.to_numeric(d[key], errors="coerce")
    for key in METRICS:
        if not d[key].dropna().between(0, 100).all():
            raise ValueError(f"{path}: {key} outside 0..100")
    if not d.n_species.gt(0).all() or not d.n_callable.between(0, d.n_species).all():
        raise ValueError(f"{path}: invalid callable denominators")
    d["callable_fraction"] = d.n_callable / d.n_species
    return d.set_index("Position")


def gene_baseline(path):
    cols = ["POS"] + [r + "_ref_gene" for r in RANKS]
    raw = pd.read_csv(path, usecols=cols, low_memory=False)
    raw.POS = pd.to_numeric(raw.POS, errors="raise").astype(int)
    if not raw.POS.between(1, 16569).all():
        raise ValueError(f"{path}: invalid POS")
    for key in cols[1:]:
        raw[key] = pd.to_numeric(raw[key], errors="coerce")
        if not raw[key].dropna().between(0, 100).all():
            raise ValueError(f"{path}: invalid gene score: {key}")
        duplicates = raw.groupby("POS")[key].nunique(dropna=True)
        if duplicates.gt(1).any():
            print(f"WARNING: {key} conflicting duplicate POS values; median used")
    return raw.groupby("POS")[cols[1:]].median().reindex(range(1, 16570))


def summarize(d, rank, group_kind, group_name, metric):
    delta = d[f"new_{metric}"] - d[f"prev_{metric}"]
    comparable = delta.dropna()
    paired = d[["gene_ci", f"prev_{metric}", f"new_{metric}"]].dropna()
    n = len(paired)
    def corr(a, b, how):
        if n < 3 or a.nunique() < 2 or b.nunique() < 2:
            return float("nan")
        return float(a.corr(b, method=how))
    previous = paired[f"prev_{metric}"]
    latest = paired[f"new_{metric}"]
    gene = paired.gene_ci
    return {
        "rank": rank, "group_kind": group_kind, "group": group_name, "metric": metric,
        "n_positions": len(d), "n_ci_paired": len(comparable),
        "n_changed": int(comparable.abs().gt(1e-6).sum()),
        "fraction_changed": float(comparable.abs().gt(1e-6).mean()) if len(comparable) else np.nan,
        "mean_absolute_ci_delta": float(comparable.abs().mean()),
        "median_absolute_ci_delta": float(comparable.abs().median()),
        "mean_signed_ci_delta": float(comparable.mean()),
        "prev_callable_fraction_mean": float(d.prev_callable_fraction.mean()),
        "new_callable_fraction_mean": float(d.new_callable_fraction.mean()),
        "mean_callable_fraction_delta": float((d.new_callable_fraction-d.prev_callable_fraction).mean()),
        "n_gene_ci_shared": n,
        "prev_pearson": corr(gene, previous, "pearson"),
        "new_pearson": corr(gene, latest, "pearson"),
        "delta_pearson": corr(gene, latest, "pearson")-corr(gene, previous, "pearson"),
        "prev_spearman": corr(gene, previous, "spearman"),
        "new_spearman": corr(gene, latest, "spearman"),
        "delta_spearman": corr(gene, latest, "spearman")-corr(gene, previous, "spearman"),
    }


def write_figures(summ, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cats = summ[(summ.group_kind == "category") & (summ.group.isin(CATEGORIES))]
    for metric in METRICS:
        sub = cats[cats.metric == metric]
        fig, axes = plt.subplots(1, 2, figsize=(13, 4.7))
        xs = np.arange(len(RANKS))
        for category in CATEGORIES:
            rows = sub[sub.group == category].set_index("rank").reindex(RANKS)
            axes[0].plot(xs, rows.mean_absolute_ci_delta, marker="o", label=category)
            axes[1].plot(xs, rows.mean_callable_fraction_delta, marker="o", label=category)
        for ax in axes:
            ax.set_xticks(xs, RANKS, rotation=25, ha="right")
            ax.grid(axis="y", alpha=0.22)
        axes[0].set_ylabel("Mean |new - previous| CI (percentage points)")
        axes[1].set_ylabel("Mean callable fraction delta (new - previous)")
        axes[0].set_title("CI changes by feature type")
        axes[1].set_title("Callability changes by feature type")
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, ncol=4, frameon=False, loc="lower center",
                   bbox_to_anchor=(0.5, -0.04))
        fig.suptitle(f"Previous vs Bouchet v2 original | {metric}")
        fig.tight_layout(rect=(0, .07, 1, .95))
        for ext in ("png", "pdf"):
            fig.savefig(out / f"{metric}_category_diagnostics.{ext}", dpi=190, bbox_inches="tight")
        plt.close(fig)

        corr = summ[(summ.group_kind == "all_gene_ci_positions") & (summ.metric == metric)]
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
        for ax, key, title in ((axes[0], "pearson", "Pearson with gene CI"),
                               (axes[1], "spearman", "Spearman with gene CI")):
            vals = corr.set_index("rank").reindex(RANKS)
            ax.plot(xs, vals[f"prev_{key}"], marker="o", label="Previous")
            ax.plot(xs, vals[f"new_{key}"], marker="o", label="Bouchet v2 original")
            ax.set_xticks(xs, RANKS, rotation=25, ha="right")
            ax.set_title(title)
            ax.grid(axis="y", alpha=.22)
        axes[0].legend(frameon=False)
        fig.suptitle(f"Shared gene CI positions | {metric}")
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(out / f"{metric}_gene_ci_correlations.{ext}", dpi=190, bbox_inches="tight")
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous-root", required=True,
                        help="Explicit previous pad100 root ({rank}/conservation/conservation_ci.csv)")
    parser.add_argument("--latest-root", default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100")
    parser.add_argument("--annotation-csv", default="data/2026_10_10_mito_cons_anns_main.csv")
    parser.add_argument("--human-genbank", default="data/sequence.gb")
    parser.add_argument("--out-dir", default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/previous_vs_latest_diagnostics")
    args = parser.parse_args()
    previous_root = Path(args.previous_root).resolve()
    latest_root = Path(args.latest_root).resolve()
    if previous_root == latest_root:
        raise ValueError("Previous and latest roots point to the same directory")
    genes, classes = human_features(args.human_genbank)
    baseline = gene_baseline(args.annotation_csv)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for rank in RANKS:
        old = load_ci(previous_root, rank)
        new = load_ci(latest_root, rank)
        if not (old["Homo sapiens"] == new["Homo sapiens"]).all():
            raise ValueError(f"{rank}: human reference bases differ")
        table = pd.DataFrame(index=range(1,16570))
        table.index.name = "POS"
        table["category"] = classes
        table["is_dloop"] = ((table.index >= 16024) | (table.index <= 576))
        table["gene_ci"] = baseline[rank+"_ref_gene"]
        for kind, d in (("prev", old), ("new", new)):
            for metric in METRICS:
                table[f"{kind}_{metric}"] = d[metric]
            table[f"{kind}_callable_fraction"] = d.callable_fraction
            table[f"{kind}_n_callable"] = d.n_callable
            table[f"{kind}_n_species"] = d.n_species
        for metric in METRICS:
            rows.append(summarize(table, rank, "whole_genome", "all", metric))
            rows.append(summarize(table[~table.is_dloop], rank, "non_dloop", "non_dloop", metric))
            subset = table[table.gene_ci.notna()]
            rows.append(summarize(subset, rank, "all_gene_ci_positions", "all_gene_ci_positions", metric))
            for category in CATEGORIES:
                part = table[table.category == category]
                rows.append(summarize(part, rank, "category", category, metric))
            for name, category, positions in genes:
                part = table.loc[positions]
                row = summarize(part, rank, "gene", name, metric)
                row["gene_category"] = category
                rows.append(row)
        table.to_csv(out / f"{rank}_position_diagnostics.csv")
        print(f"{rank}: {len(table)} positions; previous={previous_root}; latest={latest_root}")
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "diagnostics_all_groups.csv", index=False)
    summary[summary.group_kind=="gene"].sort_values(
        ["rank", "metric", "mean_absolute_ci_delta"], ascending=[True, True, False]
    ).to_csv(out / "genes_ranked_by_ci_change.csv", index=False)
    summary[summary.group_kind.isin(["category","non_dloop","all_gene_ci_positions"])].to_csv(
        out / "region_and_gene_ci_summary.csv", index=False)
    write_figures(summary, out)
    metadata = {
        "previous_root": str(previous_root),
        "latest_root": str(latest_root),
        "annotation_csv": str(Path(args.annotation_csv).resolve()),
        "human_genbank": str(Path(args.human_genbank).resolve()),
        "ranks": RANKS, "metrics": METRICS,
        "baseline_for_latest": "conservation/conservation_ci.csv (primary-block, not overlap mean)",
        "definition": "One row per human position; per-gene overlap positions counted for each gene, but only once per category; correlations use same previous/new/gene-CI cohort",
        "note": "Differences cannot by themselves attribute effects to species filtering, MAFFT, annotations or control region."
    }
    (out/"provenance.json").write_text(json.dumps(metadata, indent=2)+"\n")
    display = summary[summary.group_kind=="all_gene_ci_positions"]
    print("\nCorrelation at shared gene CI positions:\n")
    print(display[["rank","metric","n_gene_ci_shared","prev_pearson","new_pearson",
                   "prev_spearman","new_spearman"]].to_string(index=False))
    print("Saved:", out)


if __name__=="__main__":
    main()
