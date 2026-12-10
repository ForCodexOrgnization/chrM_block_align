#!/usr/bin/env python3
"""Gene CI scatter plots: old vs Bouchet v2 overlap mean, human CR excluded."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from plot_gene_vs_genbank_trnascan_pad100 import RANKS,COLOR,old_scores,new_scores,categories_from_genbank,scatter
from plot_gene_vs_chrm_ci_exclude_dloop import get_dloop_positions

def plot(a,metric):
    excluded=get_dloop_positions(a.human_genbank)
    if len(excluded)!=1122:raise ValueError("Expected 1122 human CR positions")
    historic=old_scores(a.annotation_csv)
    cats=categories_from_genbank(a.human_genbank)
    positions=cats.index
    keep=~positions.isin(excluded)
    fig,axes=plt.subplots(5,4,figsize=(21,17),sharex=True,sharey=True)
    summary=[];paired=[]
    out=Path(a.out_dir);out.mkdir(parents=True,exist_ok=True)
    for i,rank in enumerate(RANKS):
        file=Path(a.latest_root)/rank/"overlap_aware_ci/mean/conservation_ci.csv"
        if not file.is_file():raise FileNotFoundError(file)
        new=new_scores(file,metric).reindex(positions).to_numpy(float)
        gene=historic[f"{rank}_ref_gene"].reindex(positions).to_numpy(float)
        old=historic[f"{rank}_rot_ref"].reindex(positions).to_numpy(float)
        mask=keep & np.isfinite(new)&np.isfinite(gene)&np.isfinite(old)
        xold=old[mask];xnew=new[mask];y=gene[mask];colors=cats.to_numpy()[mask]
        p=positions.to_numpy()[mask]
        if len(p)<3 or set(p).intersection(excluded):raise ValueError(f"Bad cohort: {rank}")
        paired.append(pd.DataFrame({"rank":rank,"metric":metric,"POS":p,"gene_ci":y,"old_ci":xold,"bouchet_mean_ci":xnew,"category":colors}))
        for method,ax,x in (("old",axes.flat[2*i],xold),("bouchet_v2_mean",axes.flat[2*i+1],xnew)):
            name=f"{rank} ({'old' if method=='old' else 'Bouchet v2 mean'})"
            n,r,rho=scatter(ax,x,y,colors,name)
            summary.append(dict(rank=rank,method=method,metric=metric,n_positions=n,
                                n_control_region_excluded=len(excluded),pearson_r=r,spearman_rho=rho))
    for ax in axes.flat:
        ax.set_xlabel("chrM CI",fontsize=8);ax.set_ylabel("gene CI",fontsize=8)
        ax.tick_params(labelsize=7)
    legend=[Line2D([0],[0],marker="o",linestyle="",markersize=6,color=COLOR[k],label=k) for k in COLOR]
    fig.legend(handles=legend,loc="upper center",ncol=4,frameon=False,bbox_to_anchor=(.5,.967),fontsize=9)
    fig.suptitle(f"Gene vs chrM CI: OLD vs Bouchet v2 mean | {metric} | control region excluded",fontsize=13,fontweight="bold",y=.996)
    fig.tight_layout(rect=[0,0,1,.944])
    stem=f"old_vs_bouchet_v2_mean_no_control_region_{metric}"
    for ext in ("png","pdf"):fig.savefig(out/f"{stem}.{ext}",dpi=220)
    plt.close(fig)
    pd.DataFrame(summary).to_csv(out/f"{stem}_correlations.csv",index=False)
    pd.concat(paired,ignore_index=True).to_csv(out/f"{stem}_paired_positions.csv",index=False)
    print("Saved:",out/stem)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--annotation-csv",default="data/2026_10_10_mito_cons_anns_main.csv")
    parser.add_argument("--human-genbank",default="data/sequence.gb")
    parser.add_argument("--latest-root",default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/pad100")
    parser.add_argument("--metric",choices=["CI_MSA","CI_callable","both"],default="both")
    parser.add_argument("--out-dir",default="block_results_genbank_trnascan_mitos_fallback_cr_bouchet_filtered_v2/gene_ci_old_vs_mean_no_control_region")
    a=parser.parse_args()
    for metric in (("CI_MSA","CI_callable") if a.metric=="both" else (a.metric,)):plot(a,metric)
