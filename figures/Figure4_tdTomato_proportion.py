from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common_plot import maybe_set_arial, GROUP_EXCHANGER, BASIC_ORDER, BASIC_COLOR, finish_axis, savefig

def load_data(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=0, index_col=2, encoding="unicode_escape")
    df["group"] = df["group"].replace(GROUP_EXCHANGER)
    if df["Math_tdT_proportion"].max() <= 1:
        df["Math_tdT_proportion"] *= 100
    return df

def pointplot_over_time(df, tmx_inject: int, output: Path, stzhfd_only: bool = False):
    sub = df[(df["TMX_inject"] == tmx_inject)].copy()
    if tmx_inject == 20:
        sub = sub[sub["Age"] != 26]
    if tmx_inject == 5:
        sub = sub[sub["Age"] != 68]
    if stzhfd_only:
        if tmx_inject == 5:
            sub = sub[((sub["group"] == "SH")) | ((sub["group"] == "NN") & (sub["Age"] == 7))].copy()
            sub["group"] = sub["group"].replace({"NN": "SH"})
            palette = {"SH": "#d62728"}
        else:
            sub = sub[sub["group"] == "SH"].copy()
            palette = {"SH": "#d62728"}
    else:
        palette = BASIC_COLOR
    summary = sub.groupby(["group", "Age"]).mean(numeric_only=True)[["Math_tdT_proportion"]].reset_index()
    sub["Age"] = sub["Age"].astype(float); summary["Age"] = summary["Age"].astype(float)

    fig, ax = plt.subplots(figsize=(50/25.4, 45/25.4) if stzhfd_only and tmx_inject == 20 else (42/25.4, 50/25.4))
    sns.lineplot(
        ax=ax, data=sub, x="Age", y="Math_tdT_proportion", hue="group",
        hue_order=["SH"] if stzhfd_only else BASIC_ORDER, palette=palette,
        estimator="mean", errorbar="se", err_style="bars",
        err_kws={"elinewidth": 1, "capthick": 1, "capsize": 2.5},
        linewidth=1.2, marker=None, zorder=2,
    )
    sns.scatterplot(
        ax=ax, data=summary, x="Age", y="Math_tdT_proportion", hue="group",
        hue_order=["SH"] if stzhfd_only else BASIC_ORDER, palette=palette,
        s=50 if stzhfd_only else 10, zorder=3, linewidths=0.5 if not stzhfd_only else 1,
        edgecolors="black", legend=False,
    )
    xticks = np.sort(np.unique(np.r_[sub["Age"].values, summary["Age"].values]))
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(int(x)) if float(x).is_integer() else f"{x:g}" for x in xticks], fontsize=7)
    ax.set_xlim(left=0)
    ax.set_xlabel("Age (week)", fontsize=7)
    ax.set_ylabel("tdTomato area (%)", fontsize=7)
    if stzhfd_only and tmx_inject == 20:
        ax.set_ylim(0, 35); ax.set_yticks([0, 10, 20, 30])
    finish_axis(ax)
    savefig(fig, output)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tdt-table", required=True, help="tdTomato_proportion.txt")
    p.add_argument("--outdir", default="figure_outputs/Figure4")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    df = load_data(Path(args.tdt_table))
    outdir = Path(args.outdir)
    pointplot_over_time(df, 5, outdir / "Figure4_TMX4wk_all.svg", stzhfd_only=False)
    pointplot_over_time(df, 5, outdir / "Figure4_TMX4wk_STZHFD.svg", stzhfd_only=True)
    pointplot_over_time(df, 12, outdir / "Figure4_TMX12wk_all.svg", stzhfd_only=False)
    pointplot_over_time(df, 12, outdir / "Figure4_TMX12wk_STZHFD.svg", stzhfd_only=True)
    pointplot_over_time(df, 20, outdir / "Figure4_TMX20wk_all.svg", stzhfd_only=False)
    pointplot_over_time(df, 20, outdir / "Figure4_TMX20wk_STZHFD.svg", stzhfd_only=True)

if __name__ == "__main__":
    main()
