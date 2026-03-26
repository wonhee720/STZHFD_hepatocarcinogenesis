from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common_plot import maybe_set_arial, finish_axis, savefig

PALETTE_TUMORS = {
    "NH_Tumor": "#1f77b4",
    "SN_Tumor": "#ff7f0e",
    "SH_Tumor": "#d62728",
    "tdT+_Tumor": "#cc177e",
}

def load_data(tsv_path: Path) -> pd.DataFrame:
    df = pd.read_csv(tsv_path, sep="\t", index_col=0)
    if "SBS-total" not in df.columns:
        sbs = ["SBS-A", "SBS-B", "SBS-C", "SBS-D", "SBS-E"]
        df["SBS-total"] = df[sbs].sum(axis=1)
    return df[df["Type"].isin(["NH_Tumor", "SN_Tumor", "SH_Tumor", "tdT+_Tumor"])].fillna(0)

def plot_total(df: pd.DataFrame, outdir: Path):
    fig, ax = plt.subplots(figsize=(30/25.4, 50/25.4))
    sns.boxplot(ax=ax, data=df, x="Type", y="SBS-total", hue="Type", linewidth=0.5, linecolor="black",
                fliersize=0, palette=PALETTE_TUMORS)
    sns.stripplot(ax=ax, data=df, x="Type", y="SBS-total", hue="Type", dodge=False, linewidth=0.5,
                  size=4, zorder=6, legend=False, edgecolor="black", palette=PALETTE_TUMORS)
    ax.set_xticklabels(["NH-Tumor", "SN-Tumor", "SH-Tumor", "tdT+ Tumor"], rotation=90)
    ax.set_ylabel("Mutations/Mbp", fontsize=7)
    ax.set_xlabel("")
    ax.set_yscale("log")
    finish_axis(ax)
    savefig(fig, outdir / "Figure2_mutation_rate_boxplot.svg")

def plot_per_signature(df: pd.DataFrame, outdir: Path):
    for sig in ["SBS-E", "SBS-A", "SBS-B", "SBS-C", "SBS-D"]:
        fig, ax = plt.subplots(figsize=(20/25.4, 40/25.4))
        sns.boxplot(ax=ax, data=df, x="Type", y=sig, hue="Type", linewidth=0.5, linecolor="black",
                    fliersize=0, palette=PALETTE_TUMORS)
        sns.stripplot(ax=ax, data=df, x="Type", y=sig, hue="Type", dodge=False, linewidth=0.5,
                      size=4, zorder=6, legend=False, edgecolor="black", palette=PALETTE_TUMORS)
        ax.set_xticklabels(["NH-Tumor", "SN-Tumor", "SH-Tumor", "tdT+ Tumor"], rotation=90)
        ax.set_ylabel(f"{sig} per Mbp")
        ax.set_xlabel("")
        finish_axis(ax)
        savefig(fig, outdir / f"Figure2_{sig}_boxplot.svg")

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mutrate-tsv", required=True, help="mutation_rate.tsv")
    p.add_argument("--outdir", default="figure_outputs/Figure2")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    df = load_data(Path(args.mutrate_tsv))
    outdir = Path(args.outdir)
    plot_total(df, outdir)
    plot_per_signature(df, outdir)

if __name__ == "__main__":
    main()
