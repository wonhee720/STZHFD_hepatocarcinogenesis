from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Rectangle
from common_plot import maybe_set_arial, savefig

REPLACE_MAP = {"WNT_B-catenin":1, "p53":2, "RAS/PI3K":3, "Chromatin_modifier":4, "DNA_repair":5, "Others":6}
PALETTE = {0:'white', 4:"#CC79A7", 3:"#56B4E9", 1:"#D55E00", 2:"#F0E442", 5:"#B7E4C7", 6:"gray"}

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--oncogrid", required=True, help="Oncogrid_table.txt")
    p.add_argument("--outdir", default="figure_outputs/Figure2")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font, font_size=5)
    df = pd.read_csv(args.oncogrid, sep="\t", index_col=0).replace(REPLACE_MAP).fillna(0)
    values = sorted(PALETTE.keys())
    colors = [PALETTE[v] for v in values]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(values + [max(values)+1], cmap.N)
    fig, ax = plt.subplots(figsize=(65/25.4, 50/25.4))
    sns.heatmap(df, cmap=cmap, norm=norm, cbar=False, linewidths=0.5, linecolor="gray", square=False, ax=ax)
    rect = Rectangle((0,0), df.shape[1], df.shape[0], fill=False, edgecolor="black", linewidth=0.5)
    ax.add_patch(rect)
    savefig(fig, Path(args.outdir) / "Figure2_driver_oncogrid.svg")

if __name__ == "__main__":
    main()
