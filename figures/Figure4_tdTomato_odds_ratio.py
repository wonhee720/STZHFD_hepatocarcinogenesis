from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common_plot import maybe_set_arial, savefig

def compute_or(df_tdT_pos: pd.DataFrame, tumor_prop: pd.Series, baseline_age: str, compare_ages: list[str]) -> pd.DataFrame:
    tmp_ls = []
    for age in compare_ages:
        _df = df_tdT_pos[df_tdT_pos["Age"].astype(str) == age].rename(columns={"Math_tdT_proportion": f"prop_{age}w"})
        _df_sub = _df[[f"prop_{age}w"]].copy()
        _df_sub.index = ["Positive"]
        _df_sub.loc["Negative", f"prop_{age}w"] = 100 - _df_sub.loc["Positive", f"prop_{age}w"]
        tmp_ls.append(_df_sub[[f"prop_{age}w"]])
    tdT_pos = pd.concat(tmp_ls, axis=1)
    tdT_tumor = pd.DataFrame({"prop_tdTtumor": tumor_prop})
    tdT = pd.concat([tdT_pos, tdT_tumor], axis=1)
    out = pd.DataFrame()
    for age in compare_ages[1:] + ["tdTtumor"]:
        target = f"prop_{age}w" if age != "tdTtumor" else "prop_tdTtumor"
        out.loc["OR", f"{baseline_age}w-{age}w" if age != "tdTtumor" else f"{baseline_age}w-tdTtumor"] = (
            (tdT.loc["Positive", target] / tdT.loc["Negative", target]) /
            (tdT.loc["Positive", f"prop_{baseline_age}w"] / tdT.loc["Negative", f"prop_{baseline_age}w"])
        )
    return out.T

def plot_or(df_or: pd.DataFrame, labels: list[str], output: Path):
    fig, ax = plt.subplots(figsize=(20/25.4, 37/25.4))
    sns.barplot(ax=ax, data=df_or.T if "OR" in df_or.index else df_or, linewidth=0.5, capsize=0.3, zorder=5,
                errorbar='se', err_kws={'color':'black','linewidth':0.5},
                palette=['white', '#dea9a9', '#da6869', '#d62728'][: len(labels)])
    ax.set_xlabel(""); ax.set_ylabel("OR (vs. baseline)")
    ax.set_xticklabels(labels, rotation=45, ha="right", ma="right")
    savefig(fig, output)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tdt-summary", required=True, help="Long table containing Age/group/Math_tdT_proportion") # tdTomato_proportion.txt
    p.add_argument("--tumor-prop", required=True, help="TSV/CSV with tdT positive and negative tumor proportions")
    p.add_argument("--baseline-age", default="22")
    p.add_argument("--compare-ages", nargs="+", default=["22", "32", "44", "56"])
    p.add_argument("--outdir", default="figure_outputs/Figure4")
    p.add_argument("--font", default=None)
    args = p.parse_args()
    maybe_set_arial(args.font)
    df = pd.read_csv(args.tdt_summary, sep=None, engine="python")
    tumor = pd.read_csv(args.tumor_prop, sep=None, engine="python")
    if "tdT" in tumor.columns and "prop" in tumor.columns:
        tumor_prop = tumor.groupby("tdT").mean(numeric_only=True)["prop"]
    else:
        raise ValueError("tumor proportion table must contain tdT and prop columns")
    df_sh = df[df["group"] == "SH"][["Age", "Math_tdT_proportion"]].groupby("Age").mean().reset_index()
    df_or = compute_or(df_sh, tumor_prop, args.baseline_age, args.compare_ages)
    plot_or(df_or, [f"SH-{x}w" for x in args.compare_ages[1:]] + ["SH-tdT(+) tumors"], Path(args.outdir) / "Figure4_tdT_OR.svg")

if __name__ == "__main__":
    main()
