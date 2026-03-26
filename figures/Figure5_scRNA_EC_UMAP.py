from __future__ import annotations
import argparse
from pathlib import Path
import scanpy as sc
import matplotlib.pyplot as plt
from common_plot import maybe_set_arial, savefig

NAME_CHANGER = {
    'Cycling_EC':"Cycling EC", 'Pericentral_LSEC': "Pericentral LSEC", 'Pericentral_LVEC':"Pericentral LVEC",
    'Periportal_LSEC': "Periportal LSEC", 'Periportal_LVEC':"Periportal LVEC",
    'hiMT-OXPHOS-Rib_LSEC':"Stressed LSEC", 'hiMT_loOXPHOS_LSEC':"Stressed LSEC",
}

# demo: demo.EC.h5ad

def prepare(adata):
    adata = adata[adata.obs.anno1.isin(list(NAME_CHANGER.keys()))].copy()
    adata.obs["anno_figure"] = adata.obs["anno1"].map(NAME_CHANGER)
    adata.obs["Group"] = adata.obs["Group"].cat.reorder_categories(['NCD20wk','HFD20wk','STZNCD20wk','STZHFD20wk'])
    return adata

def plot_ec_umap(adata, output: Path):
    fig, ax = plt.subplots(figsize=(60/25.4, 60/25.4))
    sc.pl.umap(adata=adata, color="anno_figure", legend_loc="on data", alpha=0.7, legend_fontsize=5, size=1,
               frameon=False, title="", show=False, ax=ax)
    savefig(fig, output)

def plot_gene_umaps(adata, genes, outdir: Path):
    for gene in genes:
        fig, ax = plt.subplots(figsize=(40/25.4, 30/25.4))
        sc.pl.umap(adata=adata, color=gene, legend_loc="on data", alpha=0.7, legend_fontsize=5, size=1,
                   frameon=False, title=gene, show=False, ax=ax)
        savefig(fig, outdir / f"Figure5_EC_{gene}_UMAP.svg")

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
    plot_ec_umap(adata, outdir / "Figure5_EC_UMAP.svg")
    plot_gene_umaps(adata, ["Vwf","Lyve1","Wnt2","Efnb2","Rspo3","Wnt9b","Nrg1","Glp1r"], outdir)

if __name__ == "__main__":
    main()
