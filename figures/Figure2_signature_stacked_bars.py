from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from common_plot import maybe_set_arial, savefig

SIG_COLOR = {
    "SBS-E": "#7f7f7f",
    "SBS-A": "#d62728",
    "SBS-B": "#ff7f0e",
    "SBS-C": "#1f77b4",
    "SBS-D": "#2ca02c",
}
DEFAULT_ORDER = ["SBS-E", "SBS-A", "SBS-B", "SBS-C", "SBS-D"]

def load_plot_df(tsv_path: Path, sample_order: list[str] | None = None, id_map: dict[str, str] | None = None) -> pd.DataFrame:
    df = pd.read_csv(tsv_path, sep="\t", index_col=0)
    df = df[df["Type"].isin(["SH_Tumor", "NH_Tumor", "SN_Tumor", "tdT+_Tumor"])].copy()
    plot_df = df[DEFAULT_ORDER].fillna(0)
    if id_map:
        plot_df.index = [id_map.get(x, x) for x in plot_df.index]
    if sample_order:
        plot_df = plot_df.loc[[x for x in sample_order if x in plot_df.index], :]
    return plot_df

def add_gap_rows(plot_df: pd.DataFrame, positions=(5, 11, 21)) -> pd.DataFrame:
    out = plot_df.copy()
    shift = 0
    for i, pos in enumerate(positions, start=1):
        gap = pd.DataFrame([[0] * out.shape[1]], columns=out.columns, index=[f"gap{i}"])
        out = pd.concat([out.iloc[:pos+shift], gap, out.iloc[pos+shift:]])
        shift += 1
    return out

def plot_stacked(plot_df: pd.DataFrame, output: Path, percent: bool = False):
    if percent:
        plot_df = plot_df.div(plot_df.sum(axis=1).replace(0, np.nan), axis=0) * 100
    fig, ax = plt.subplots(figsize=(80/25.4, 30/25.4 if not percent else 12/25.4))
    x = np.arange(len(plot_df))
    bottom = np.zeros(len(plot_df))
    for col in plot_df.columns:
        heights = plot_df[col].fillna(0).values
        ax.bar(x, heights, bottom=bottom, color=SIG_COLOR.get(col, "gray"), edgecolor="black", linewidth=0.5, label=col)
        bottom += heights
    gap_positions = [i for i, lab in enumerate(plot_df.index) if str(lab).startswith("gap")]
    visible_xticks = [i for i in range(len(plot_df)) if i not in gap_positions]
    visible_labels = [lab for i, lab in enumerate(plot_df.index) if i not in gap_positions]
    ax.set_xticks(visible_xticks)
    ax.set_xticklabels(visible_labels, rotation=90, ha="center")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.5)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.set_ylabel("%" if percent else "Mutations/Mbp")
    savefig(fig, output)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mutrate-tsv", required=True) # mutation_rate.tsv
    p.add_argument("--sample-order", default=None, help="Optional text file with one sample ID per line")
    p.add_argument("--outdir", default="figure_outputs/Figure2")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    sample_order = None
    if args.sample_order:
        sample_order = [x.strip() for x in Path(args.sample_order).read_text(encoding="utf-8").splitlines() if x.strip()]
    plot_df = load_plot_df(Path(args.mutrate_tsv), sample_order=sample_order)
    plot_df = add_gap_rows(plot_df)
    outdir = Path(args.outdir)
    plot_stacked(plot_df, outdir / "Figure2_signature_stacked.svg", percent=False)
    plot_stacked(plot_df, outdir / "Figure2_signature_stacked_percent.svg", percent=True)

if __name__ == "__main__":
    main()
