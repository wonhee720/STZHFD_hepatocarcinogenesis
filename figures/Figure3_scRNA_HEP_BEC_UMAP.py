from __future__ import annotations
import argparse
from pathlib import Path
import scanpy as sc
import matplotlib.pyplot as plt
from common_plot import maybe_set_arial, AGE_CHANGER, AGE_CHANGER2, BASIC_ORDER_AGE, BASIC_COLOR_AGE, BASIC_COLOR_AGE2, CELL_TYPE_PALETTE, savefig

NAME_CHANGER = {
    'BEC':'BEC', 'TEC':"TEC", 'Proliferating_Hep':"Proliferating Hep", 'Senescent_Hep':"Senescent Hep",
    'Midlobular_Hep_RTK':"Midlobular Hep-RTK", 'Pericentral_Hep_Ox':"Pericentral Hep-Ox", 'Periportal_Hep_Ox':"Periportal Hep-Ox",
    'Periportal_Hep_RTK':"Periportal Hep-RTK"
}
NAME_CHANGER3 = {
    'BEC':'BEC','BEC_fibrogenic':"BEC", "TEC_BEC-like":"BEC-like TEC", "TEC_Hep-like":"Hep-like TEC", "Proliferating_Hep":"Proliferating Hep",
    'Senescent_Hep':"Senescent Hep", "Midlobular_Hep_RTK":"Midlobular Hep-RTK", "Pericentral_Hep_Ox":"Pericentral Hep-Ox",
    "Periportal_Hep_Ox":"Periportal Hep-Ox", "Periportal_Hep_RTK":"Periportal Hep-RTK"
}

# demo adata: demo.Hep_BEC.h5ad

def prepare(adata):
    adata.obs["anno_figure"] = adata.obs["anno2"].map(NAME_CHANGER)
    adata.obs["anno_figure3"] = adata.obs["anno1"].map(NAME_CHANGER3)
    adata.obs["anno_figure2"] = adata.obs["anno1"].apply(lambda x: "Hepatocyte" if x not in ['BEC','BEC_fibrogenic','TEC_BEC-like','TEC_Hep-like'] else x)
    adata.obs["anno_figure2"] = adata.obs["anno_figure2"].replace({"BEC_fibrogenic": "BEC"})
    adata.obs["Age_figure"] = adata.obs["Age"].map(AGE_CHANGER).astype("category")
    adata.obs["Age_figure"] = adata.obs["Age_figure"].cat.reorder_categories(BASIC_ORDER_AGE + ["SH-44wk"])
    adata.obs["Age_figure2"] = adata.obs["Age"].map(AGE_CHANGER2).astype("category")
    adata.obs["Age_figure2"] = adata.obs["Age_figure2"].cat.reorder_categories(["NN","NH","SN","SH"])
    return adata[~adata.obs["Age"].str.contains("44wk")].copy()

def plot_umap(adata, color, figsize, output, palette=None):
    fig, ax = plt.subplots(figsize=figsize)
    sc.pl.umap(adata=adata, color=color, legend_loc="on data" if color in ["anno_figure","anno_figure3","anno_figure2"] else None,
               alpha=0.5, legend_fontsize=5, size=5 if color == "anno_figure2" else 3,
               frameon=False, title="", palette=palette, show=False, ax=ax)
    savefig(fig, output)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--outdir", default="figure_outputs/Figure3")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font, font_size=5)
    sc.set_figure_params(vector_friendly=True, dpi_save=3000, fontsize=5)
    adata = sc.read(args.h5ad)
    adata = prepare(adata)
    outdir = Path(args.outdir)
    plot_umap(adata, "anno_figure", (50/25.4, 70/25.4), outdir / "Figure3_Hep_BEC_UMAP.svg")
    plot_umap(adata, "anno_figure3", (50/25.4, 70/25.4), outdir / "Figure3_Hep_BEC_UMAP_v3.svg")
    plot_umap(adata, "anno_figure2", (68/25.4, 57/25.4), outdir / "Figure3_Hep_BEC_simple_UMAP.svg", palette=CELL_TYPE_PALETTE)
    plot_umap(adata, "Age_figure", (68/25.4, 57/25.4), outdir / "Figure3_Hep_BEC_group_UMAP.svg", palette=BASIC_COLOR_AGE)
    plot_umap(adata, "Age_figure2", (55/25.4, 47/25.4), outdir / "Figure3_Hep_BEC_group2_UMAP.svg", palette=BASIC_COLOR_AGE2)

if __name__ == "__main__":
    main()
