#!/usr/bin/env python3
"""Compare Bouchet filtered-v2 conservation with historical chrM CI per human site.

Inputs: historical POS/{rank}_rot_ref and new rank conservation_ci.csv.
One comparison per position per rank. Produces two metric panels and a
summary, using both all nonmissing positions and excluding old zeros.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

RANKS = ("kingdom", "phylum", "subphylum", "superclass", "class",
         "superorder", "order", "suborder", "infraorder", "parvorder")
METRICS = ("CI_MSA", "CI_callable")


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--old-csv",default="data/2026_10_10_mito_cons_anns_main.csv")
    p.add_argument("--results-root",default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100")
    p.add_argument("--out-dir",default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/old_ci_correlation")
    a=p.parse_args()
    old_path=Path(a.old_csv)
    if not old_path.is_file():raise FileNotFoundError(f"Historical CI CSV not found: {old_path}")
    old_cols=["POS"]+[r+"_rot_ref" for r in RANKS]
    old=pd.read_csv(old_path,usecols=old_cols,low_memory=False)
    old["POS"]=pd.to_numeric(old.POS,errors="raise").astype(int)
    if not old.POS.between(1,16569).all():
        raise ValueError("Historical POS outside 1..16569")
    for col in old_cols[1:]:
        old[col]=pd.to_numeric(old[col],errors="coerce")
        if not old[col].dropna().between(0,100).all():
            raise ValueError(f"Historical score outside 0..100: {col}")
        # Alternative alleles at the same reference position may repeat, but
        # they must not disagree on rank-level historical CI.
        conflicts=old.groupby("POS")[col].nunique(dropna=True).gt(1)
        if conflicts.any():
            raise ValueError(f"Conflicting historical CI across ALT rows: {col}, POS={conflicts[conflicts].index[:10].tolist()}")
    old=old.groupby("POS",as_index=False).first()
    root=Path(a.results_root)
    output=Path(a.out_dir)
    output.mkdir(parents=True,exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    stats=[]
    for metric in METRICS:
        fig,axes=plt.subplots(2,5,figsize=(20,9),sharex=True,sharey=True)
        for rank,ax in zip(RANKS,axes.flat):
            path=root/rank/"conservation"/"conservation_ci.csv"
            if not path.is_file():raise FileNotFoundError(path)
            new=pd.read_csv(path,usecols=["Position",metric,"n_species","n_callable"])
            if len(new)!=16569 or new.Position.tolist()!=list(range(1,16570)):
                raise ValueError(f"{path}: expected unique ordered positions 1..16569")
            new[metric]=pd.to_numeric(new[metric],errors="coerce")
            if not new[metric].dropna().between(0,100).all():
                raise ValueError(f"{path}: {metric} outside 0..100")
            df=old[["POS",rank+"_rot_ref"]].merge(new,left_on="POS",right_on="Position",how="inner",validate="one_to_one")
            df=df.rename(columns={rank+"_rot_ref":"old",metric:"new"})
            paired=df[["POS","old","new","n_species","n_callable"]].replace([np.inf,-np.inf],np.nan).dropna(subset=["old","new"])
            paired.to_csv(output/f"{rank}_{metric}_paired_positions.csv",index=False)
            ax.scatter(paired.old,paired.new,s=3,alpha=.12,color="#286BA1",rasterized=True)
            ax.plot([0,100],[0,100],"k--",lw=.7,alpha=.5)
            ax.set(xlim=(0,100),ylim=(0,100),title=rank)
            for subset_name,sub in [("all_nonmissing",paired),("exclude_old_zero",paired[paired.old!=0])]:
                valid=len(sub)>=3 and sub.old.nunique()>1 and sub.new.nunique()>1
                r=float(sub.old.corr(sub.new,method="pearson")) if valid else np.nan
                rho=float(sub.old.corr(sub.new,method="spearman")) if valid else np.nan
                delta=sub.new-sub.old
                stats.append(dict(rank=rank,metric=metric,cohort=subset_name,
                    n_positions=len(sub),old_zero_fraction=float((paired.old==0).mean()) if len(paired) else np.nan,
                    pearson_r=r,spearman_rho=rho,
                    mae=float(delta.abs().mean()) if len(sub) else np.nan,
                    mean_delta=float(delta.mean()) if len(sub) else np.nan,
                    old_mean=float(sub.old.mean()) if len(sub) else np.nan,
                    new_mean=float(sub.new.mean()) if len(sub) else np.nan))
                if subset_name=="all_nonmissing":
                    ax.text(.035,.96,f"Pearson {r:.3f}\nSpearman {rho:.3f}\nn={len(sub):,}",
                            transform=ax.transAxes,va="top",fontsize=9,
                            bbox=dict(facecolor="white",alpha=.8,edgecolor="none"))
        for ax in axes[-1]:ax.set_xlabel("Historical CI (0-100)")
        for row in axes:row[0].set_ylabel(f"Filtered v2 {metric} (0-100)")
        fig.suptitle(f"Old whole-chrM CI vs Bouchet filtered block MSA: {metric}")
        fig.tight_layout()
        for ext in ("png","pdf"):
            fig.savefig(output/f"old_vs_bouchet_v2_{metric}.{ext}",dpi=180)
        plt.close(fig)
    summary=pd.DataFrame(stats)
    summary.to_csv(output/"correlation_summary.csv",index=False)
    print(summary[["rank","metric","cohort","n_positions","pearson_r","spearman_rho","mae","old_zero_fraction"]].to_string(index=False))
    print("Outputs:",output)


if __name__=="__main__":
    main()
