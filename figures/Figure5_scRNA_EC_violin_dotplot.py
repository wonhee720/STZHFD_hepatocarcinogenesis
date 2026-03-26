from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from common_plot import maybe_set_arial, savefig

def violin_wrap_v2(adata, markers, groupby, order=None, figsize=(8,6), **kwargs):
    fig, ax = plt.subplots(figsize=figsize)
    sc.pl.violin(adata, ax=ax, keys=markers, groupby=groupby, order=order, show=False, **kwargs)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(True); ax.spines['left'].set_visible(True)
    ax.spines['bottom'].set_linewidth(0.5); ax.spines['left'].set_linewidth(0.5)
    return fig, ax

# demo: demo.EC.h5ad

def prepare(adata):
    keep = ['Pericentral_LVEC','Pericentral_LSEC','Periportal_LSEC','Periportal_LVEC','Cycling_EC','hiMT_loOXPHOS_LSEC','hiMT-OXPHOS-Rib_LSEC']
    name_changer = {'Cycling_EC':"Cycling EC", 'Pericentral_LSEC': "Pericentral LSEC", 'Pericentral_LVEC':"Pericentral LVEC",
                    'Periportal_LSEC': "Periportal LSEC", 'Periportal_LVEC':"Periportal LVEC",
                    'hiMT-OXPHOS-Rib_LSEC':"Stressed LSEC", 'hiMT_loOXPHOS_LSEC':"Stressed LSEC"}
    adata = adata[adata.obs.anno1.isin(keep)].copy()
    adata.obs["anno_figure"] = adata.obs["anno1"].map(name_changer)
    adata.obs["Group"] = adata.obs["Group"].cat.reorder_categories(['NCD20wk','HFD20wk','STZNCD20wk','STZHFD20wk'])
    return adata

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--outdir", default="figure_outputs/Figure5")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font, font_size=5)
    sc.set_figure_params(vector_friendly=True, dpi_save=3000, fontsize=5)
    adata = prepare(sc.read(args.h5ad))
    outdir = Path(args.outdir)
    pericentral = adata[adata.obs["anno_figure"].isin(["Pericentral LVEC", "Pericentral LSEC"])].copy()
    fig, ax = violin_wrap_v2(pericentral, markers=["Glp1r"], groupby="Group", order=['NCD20wk','HFD20wk','STZNCD20wk','STZHFD20wk'],
                             figsize=(55/25.4, 30/25.4), rotation=45, stripplot=False, linewidth=0.5)
    savefig(fig, outdir / "Figure5_Glp1r_violin.svg")

    dp = sc.pl.dotplot(adata, ["Wnt2","Wnt9b","Rspo3"], groupby="Group", dendrogram=False, return_fig=True, use_raw=False,
                       linewidths=0.5, categories_order=['NCD20wk','HFD20wk','STZNCD20wk','STZHFD20wk'])
    dp = dp.style(dot_edge_color='black', cmap='Reds', dot_edge_lw=0.5, size_exponent=2, largest_dot=120)
    dp.savefig(outdir / "Figure5_WNT_dotplot.svg")

    anno1_colmap = {cat: col for cat, col in zip(adata.obs["anno_figure"].cat.categories, adata.uns["anno_figure_colors"])}
    prop = pd.crosstab(adata.obs["Group"], adata.obs["anno_figure"], normalize=0).T
    prop = prop[['NCD20wk','HFD20wk','STZNCD20wk','STZHFD20wk']]
    fig2, ax2 = plt.subplots(figsize=(45/25.4, 50/25.4))
    order = ['Pericentral LVEC','Pericentral LSEC','Periportal LSEC','Periportal LVEC','Cycling EC','Stressed LSEC']
    prop.T[order].plot.bar(ax=ax2, stacked=True, legend=False, color=[anno1_colmap[x] for x in order])
    ax2.spines['top'].set_visible(False); ax2.spines['right'].set_visible(False)
    ax2.spines['bottom'].set_linewidth(0.5); ax2.spines['left'].set_linewidth(0.5)
    ax2.set_xlabel(""); ax2.set_ylabel("Proportion")
    plt.xticks(rotation=45, ha='right')
    plt.legend(bbox_to_anchor=(1, 0.95), frameon=False, fontsize=5)
    savefig(fig2, outdir / "Figure5_EC_cellprop.svg")

if __name__ == "__main__":
    main()
