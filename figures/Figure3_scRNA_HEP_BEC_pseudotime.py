from __future__ import annotations
import argparse
from pathlib import Path
import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from common_plot import maybe_set_arial, CELL_TYPE_PALETTE, savefig

NAME_CHANGER3 = {
    'BEC':'BEC','BEC_fibrogenic':"BEC", "TEC_BEC-like":"BEC-like TEC", "TEC_Hep-like":"Hep-like TEC", "Proliferating_Hep":"Proliferating Hep",
    'Senescent_Hep':"Senescent Hep", "Midlobular_Hep_RTK":"Midlobular Hep-RTK", "Pericentral_Hep_Ox":"Pericentral Hep-Ox",
    "Periportal_Hep_Ox":"Periportal Hep-Ox", "Periportal_Hep_RTK":"Periportal Hep-RTK"
}

# demo adata: demo.Hep_BEC.h5ad

def prepare(adata):
    adata.obs["anno_figure3"] = adata.obs["anno1"].map(NAME_CHANGER3)
    return adata[~adata.obs["Age"].str.contains("44wk")].copy()

def plot_pseudotime_umap(adata, outpath: Path):
    fig, ax = plt.subplots(figsize=(75/25.4, 57/25.4))
    sc.pl.umap(adata, color="dpt_pseudotime", alpha=0.5, legend_fontsize=5, size=5, frameon=False, title="", show=False, ax=ax)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False); ax.spines["left"].set_visible(False)
    savefig(fig, outpath)

def plot_gene_vs_pseudotime(adata, genes: list[str], outdir: Path):
    df = adata.to_df()[genes].copy()
    df["dpt_pseudotime"] = adata.obs["dpt_pseudotime"].values
    df["anno_figure3"] = adata.obs["anno_figure3"].values
    for gene in genes:
        fig, ax = plt.subplots(figsize=(30/25.4, 30/25.4))
        sns.scatterplot(data=df, x="dpt_pseudotime", y=gene, hue="anno_figure3", ax=ax, alpha=0.8, s=1.5, palette=CELL_TYPE_PALETTE)
        sns.regplot(data=df, x="dpt_pseudotime", y=gene, ax=ax, color="black", lowess=True, scatter_kws={"s":0})
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        savefig(fig, outdir / f"Figure3_pseudotime_{gene}.png")

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--genes", nargs="*", default=["Mgmt", "Cdkn1a", "Sox4", "Relb"])
    p.add_argument("--outdir", default="figure_outputs/Figure3")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font, font_size=5)
    sc.set_figure_params(vector_friendly=True, dpi_save=3000, fontsize=5)
    adata = prepare(sc.read(args.h5ad))
    outdir = Path(args.outdir)
    plot_pseudotime_umap(adata, outdir / "Figure3_pseudotime_UMAP.svg")
    plot_gene_vs_pseudotime(adata, args.genes, outdir)

if __name__ == "__main__":
    main()
