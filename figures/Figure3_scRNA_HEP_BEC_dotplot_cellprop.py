from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc
from common_plot import maybe_set_arial, BASIC_ORDER_AGE, CELL_TYPE_PALETTE, savefig

# demo adata: demo.Hep_BEC.h5ad

def prepare(adata):
    adata.obs["anno_figure2"] = adata.obs["anno1"].apply(lambda x: "Hepatocyte" if x not in ['BEC','BEC_fibrogenic','TEC_BEC-like','TEC_Hep-like'] else x)
    adata.obs["anno_figure2"] = adata.obs["anno_figure2"].replace({"BEC_fibrogenic": "BEC"})
    age_map = {'NCD20wk':"NN-20wk","HFD20wk":"NH-20wk","STZNCD20wk":"SN-20wk","STZHFD20wk":"SH-20wk",
               "NCD32wk":"NN-32wk","HFD32wk":'NH-32wk',"STZNCD32wk":"SN-32wk","STZHFD32wk":"SH-32wk","STZHFD44wk":"SH-44wk"}
    adata.obs["Age_figure"] = adata.obs["Age"].map(age_map)
    adata = adata[~adata.obs["Age"].str.contains("44wk")].copy()
    adata.obs["Group3"] = adata.obs["Group2"].astype(str).str.split("_", expand=True)[2]
    return adata

def make_dotplot(adata, markers, outpath: Path):
    dp = sc.pl.dotplot(adata, markers, groupby="anno_figure2", dendrogram=False, return_fig=True, use_raw=False, linewidths=0.5)
    dp = dp.style(dot_edge_color="black", cmap="Reds", dot_edge_lw=0.5, largest_dot=150)
    dp.savefig(outpath)

def make_cellprop(adata, subset: str, outpath: Path):
    if subset == "fromHep":
        data = adata[adata.obs["Group3"] == "Hep"]
    elif subset == "fromNPC":
        data = adata[adata.obs["Group3"] == "NPC"]
    else:
        data = adata
    prop = pd.crosstab(data.obs["Age_figure"], data.obs["anno_figure2"], normalize=0).T
    prop = prop[[x for x in BASIC_ORDER_AGE if x in prop.columns]]
    fig, ax = plt.subplots(figsize=(45/25.4, 35/25.4))
    prop.T.plot.bar(ax=ax, stacked=True, legend=False, color=[CELL_TYPE_PALETTE.get(x, "#cccccc") for x in prop.index])
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.5); ax.spines["bottom"].set_linewidth(0.5)
    ax.set_ylabel("Proportion")
    ax.set_xlabel("")
    plt.xticks(rotation=45, ha="right")
    plt.legend(bbox_to_anchor=(1, 0.95), frameon=False, fontsize=5)
    savefig(fig, outpath)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--outdir", default="figure_outputs/Figure3")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font, font_size=5)
    sc.set_figure_params(vector_friendly=True, dpi_save=3000, fontsize=5)
    adata = prepare(sc.read(args.h5ad))
    outdir = Path(args.outdir)
    markers = {"Marker":["Epcam","Krt19","Sox9","Slc2a2","Mgmt","Cdkn1a"]}
    make_dotplot(adata, markers, outdir / "Figure3_Hep_BEC_dotplot.svg")
    make_cellprop(adata, "all", outdir / "Figure3_Hep_BEC_cellprop.svg")
    make_cellprop(adata, "fromHep", outdir / "Figure3_Hep_BEC_cellprop_fromHep.svg")
    make_cellprop(adata, "fromNPC", outdir / "Figure3_Hep_BEC_cellprop_fromNPC.svg")

if __name__ == "__main__":
    main()
