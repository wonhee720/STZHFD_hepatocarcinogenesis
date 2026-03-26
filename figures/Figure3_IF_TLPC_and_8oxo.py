from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.ticker import MaxNLocator
from common_plot import maybe_set_arial, GROUP_EXCHANGER, BASIC_COLOR, finish_axis, savefig

def load_grouped_counts(path: Path, exclude_col: str | None = "Exclude") -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=0, index_col=0)
    if exclude_col and exclude_col in df.columns:
        df = df[df[exclude_col] == False]
    grouped = df.groupby(["Mouse", "Group"]).mean(numeric_only=True).reset_index().set_index("Mouse")
    grouped["Group"] = grouped["Group"].replace(GROUP_EXCHANGER)
    return grouped.sort_values("Counts")

def plot_barstrip(df: pd.DataFrame, ylabel: str, output: Path):
    fig, ax = plt.subplots(figsize=(33/25.4, 45/25.4))
    sns.stripplot(ax=ax, data=df, x="Group", y="Counts", dodge=False, linewidth=0.5, size=3, edgecolor="black", color="white", zorder=6)
    sns.barplot(ax=ax, data=df, x="Group", y="Counts", hue="Group", capsize=0.3, errorbar="se",
                err_kws={"linewidth":0.5, "color":"black"}, palette=BASIC_COLOR, zorder=5)
    ax.set_xticklabels([x + "-32w" for x in BASIC_COLOR.keys()], rotation=45, ha="right")
    ax.set_xlabel(""); ax.set_ylabel(ylabel)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    finish_axis(ax)
    savefig(fig, output)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tlpc", required=True, help="TLPC_count.txt")
    p.add_argument("--oxo", required=True, help="8oxodG_count.txt")
    p.add_argument("--outdir", default="figure_outputs/Figure3")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    outdir = Path(args.outdir)
    tlpc = load_grouped_counts(Path(args.tlpc))
    plot_barstrip(tlpc, "TLPC count / field", outdir / "Figure3_TLPC_count.svg")
    oxo = load_grouped_counts(Path(args.oxo), exclude_col=None)
    plot_barstrip(oxo, "8-oxo-dG+ cells / field", outdir / "Figure3_8oxo_count.svg")

if __name__ == "__main__":
    main()
