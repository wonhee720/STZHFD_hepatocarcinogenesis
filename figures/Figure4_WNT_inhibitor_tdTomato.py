from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common_plot import maybe_set_arial, finish_axis, savefig

def load_df(path: Path, group_col: str) -> pd.DataFrame: # 
    df = pd.read_csv(path, sep="\t", header=0)
    if df["Math_tdT_proportion"].max() <= 1:
        df["Math_tdT_proportion"] *= 100
    if group_col not in df.columns:
        raise ValueError(f"{group_col} not found in {path}")
    return df

def plot(df, group_col: str, order: list[str], palette: dict[str, str] | None, output: Path):
    fig, ax = plt.subplots(figsize=(20/25.4, 35/25.4))
    sns.barplot(ax=ax, data=df, x=group_col, y="Math_tdT_proportion", hue=group_col, linewidth=0.5, capsize=0.3, zorder=5,
                errorbar="se", err_kws={"color":"black","linewidth":0.5}, order=order, palette=palette, legend=True)
    white_palette = {k: "white" for k in order}
    sns.stripplot(ax=ax, data=df, x=group_col, y="Math_tdT_proportion", hue=group_col, dodge=False, linewidth=0.5,
                  palette=white_palette, order=order, size=3, zorder=6, legend=False, edgecolor="black")
    finish_axis(ax)
    ax.set_xlabel("")
    ax.set_xticklabels([x.replace("_45-55wk","").replace("_35-45wk","") for x in order], rotation=45, ha="right", ma="right")
    ax.set_ylabel("tdTomato area (%)")
    if ax.get_legend() is not None:
        ax.get_legend().remove()
    savefig(fig, output)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--late", required=True, help="WNT inhibitor late cohort table") # WNTinhibitor.txt
    p.add_argument("--outdir", default="figure_outputs/Figure4")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    outdir = Path(args.outdir)
    df_late = load_df(Path(args.late), "WNTgroup")
    palette = {"Vehicle_45-55wk":"#d62728", "10mpkg_45-55wk":"#da6869", "20mpkg_45-55wk":"#dea9a9"}
    plot(df_late, "WNTgroup", ["Vehicle_45-55wk", "10mpkg_45-55wk", "20mpkg_45-55wk"], palette,
         outdir / "Figure4_WNT_inhibitor_late.svg")

if __name__ == "__main__":
    main()
