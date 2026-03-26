from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common_plot import maybe_set_arial, GROUP_EXCHANGER, BASIC_ORDER, BASIC_COLOR, finish_axis, savefig

def load_data(excel_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_excel(excel_path, sheet_name="Tumor incidence & number", header=0)
    df = df[df["Exclude"].isna()].copy()
    df["Tumor_develop"] = df["Tumor count final"] > 0
    df = df[df["Age_Cohort"].isin([20, 32, 44, 56, 68])].copy()
    df["group"] = df["group"].replace(GROUP_EXCHANGER)

    df_inci = (
        df.groupby(["Age_Cohort", "group"])["Tumor_develop"]
          .value_counts(normalize=True)
          .rename("Tumor_incidence")
          .reset_index()
    )
    df_inci = df_inci[df_inci["Tumor_develop"]].copy()
    df_inci["Tumor_incidence"] *= 100
    fillers = [
        pd.DataFrame({"Age_Cohort":[20,32,44,56,68], "group":["NN"]*5, "Tumor_develop":[True]*5, "Tumor_incidence":[0,0,0,0,0]}),
        pd.DataFrame({"Age_Cohort":[20,32], "group":["NH","NH"], "Tumor_develop":[True,True], "Tumor_incidence":[0,0]}),
        pd.DataFrame({"Age_Cohort":[20,32], "group":["SN","SN"], "Tumor_develop":[True,True], "Tumor_incidence":[0,0]}),
        pd.DataFrame({"Age_Cohort":[20], "group":["SH"], "Tumor_develop":[True], "Tumor_incidence":[0]}),
    ]
    df_inci = pd.concat([df_inci, *fillers], ignore_index=True)
    return df, df_inci

def plot_tumor_count(df: pd.DataFrame, output_dir: Path):
    fig, ax = plt.subplots(figsize=(72/25.4, 80/25.4))
    sns.pointplot(
        ax=ax, data=df, x="Age_Cohort", y="Tumor count final", hue="group",
        linewidth=1, capsize=0.2, zorder=5, errorbar="se", markersize=1,
        err_kws={"linewidth": 1}, palette=BASIC_COLOR, hue_order=BASIC_ORDER
    )
    for group in BASIC_ORDER:
        subset = df[df["group"] == group]
        means = subset.groupby("Age_Cohort")["Tumor count final"].mean()
        for i, (_, mean_val) in enumerate(means.items()):
            ax.scatter(i, mean_val, s=70, facecolor=BASIC_COLOR[group], edgecolor="black", linewidth=1, zorder=6)
    ax.set_xticklabels(["20w", "32w", "44w", "56w", "68w"], fontsize=7)
    ax.set_xlabel("")
    ax.set_ylabel("Number of liver tumors per mouse", fontsize=7)
    finish_axis(ax)
    savefig(fig, output_dir / "Figure1_tumor_count_linepoint.svg")

def plot_tumor_incidence(df_inci: pd.DataFrame, output_dir: Path):
    fig, ax = plt.subplots(figsize=(180/25.4, 100/25.4))
    sns.pointplot(
        ax=ax, data=df_inci, x="Age_Cohort", y="Tumor_incidence", hue="group",
        linewidth=1, capsize=0.2, zorder=5, errorbar="se", markersize=10,
        err_kws={"linewidth": 0.5}, palette=BASIC_COLOR, hue_order=BASIC_ORDER
    )
    for line in ax.lines:
        line.set_markeredgecolor("black")
        line.set_markeredgewidth(1)
    ax.set_xticklabels(["20w", "32w", "44w", "56w", "68w"])
    ax.set_xlabel("")
    ax.set_ylabel("Tumor incidence (%)")
    finish_axis(ax)
    savefig(fig, output_dir / "Figure1_tumor_incidence_linepoint.svg")

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--excel", required=True, help="Mouse phenotype Excel file")
    p.add_argument("--outdir", default="figure_outputs/Figure1")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    df, df_inci = load_data(Path(args.excel))
    outdir = Path(args.outdir)
    plot_tumor_count(df, outdir)
    plot_tumor_incidence(df_inci, outdir)

if __name__ == "__main__":
    main()
