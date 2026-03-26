from __future__ import annotations

from pathlib import Path
import warnings
import logging
import itertools
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.font_manager as fm
from matplotlib.ticker import MaxNLocator
import scipy.stats as stat

warnings.filterwarnings("ignore")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

GROUP_EXCHANGER = {"NCD": "NN", "HFD": "NH", "STZNCD": "SN", "STZHFD": "SH"}
BASIC_ORDER = ["NN", "NH", "SN", "SH"]
BASIC_COLOR = {"NN": "#2ca02c", "NH": "#1f77b4", "SN": "#ff7f0e", "SH": "#d62728"}

AGE_CHANGER = {
    "NCD20wk": "NN-20wk", "HFD20wk": "NH-20wk", "STZNCD20wk": "SN-20wk", "STZHFD20wk": "SH-20wk",
    "NCD32wk": "NN-32wk", "HFD32wk": "NH-32wk", "STZNCD32wk": "SN-32wk", "STZHFD32wk": "SH-32wk",
    "STZHFD44wk": "SH-44wk",
}
AGE_CHANGER2 = {
    "NCD20wk": "NN", "HFD20wk": "NH", "STZNCD20wk": "SN", "STZHFD20wk": "SH",
    "NCD32wk": "NN", "HFD32wk": "NH", "STZNCD32wk": "SN", "STZHFD32wk": "SH",
    "STZHFD44wk": "SH",
}
BASIC_ORDER_AGE = ['NN-20wk', 'NN-32wk', 'NH-20wk', 'NH-32wk', 'SN-20wk', 'SN-32wk', 'SH-20wk', 'SH-32wk']
BASIC_COLOR_AGE = {
    'NN-20wk':'#5abf5a','NH-20wk':'#4d88b0','SN-20wk':'#faa65c','SH-20wk':"#dea9a9",
    'NN-32wk':'#2ca02c','NH-32wk':'#1f77b4','SN-32wk':'#ff7f0e','SH-32wk':"#d62728",
    'SH-44wk':"#d62728", 4:'white', 8:'white'
}
BASIC_COLOR_AGE2 = {'NN':'#2ca02c','NH':'#1f77b4','SN':'#ff7f0e','SH':"#d62728"}
CELL_TYPE_PALETTE = {
    'Hepatocyte': '#cbd5b1',
    'BEC': '#a6cee3',
    'TEC_BEC-like': '#ffcc00',
    'TEC_Hep-like': '#ff4da6',
}

def set_publication_style(font_family: str | None = None, font_size: float = 7) -> None:
    plt.rcParams['savefig.transparent'] = True
    plt.rcParams['pdf.fonttype'] = 42
    plt.rcParams['svg.fonttype'] = 'none'
    if font_family:
        plt.rcParams['font.family'] = font_family
    plt.rcParams['font.size'] = font_size
    plt.rcParams['lines.linewidth'] = 0.5
    plt.rcParams['xtick.major.width'] = 0.5
    plt.rcParams['xtick.minor.width'] = 0.5
    plt.rcParams['ytick.major.width'] = 0.5
    plt.rcParams['ytick.minor.width'] = 0.5
    plt.rcParams['axes.grid'] = False
    plt.rcParams['axes.edgecolor'] = 'black'
    plt.rcParams['axes.linewidth'] = 0.5
    plt.rcParams['legend.frameon'] = False
    plt.rcParams['axes.spines.top'] = False
    plt.rcParams['axes.spines.right'] = False

def maybe_set_arial(font_path: str | None = None) -> None:
    if font_path and Path(font_path).exists():
        font_name = fm.FontProperties(fname=font_path).get_name()
        set_publication_style(font_name)
    else:
        set_publication_style()

def f_test(x, y):
    x = np.array(x)
    x = x[~np.isnan(x)]
    y = np.array(y)
    y = y[~np.isnan(y)]
    if len(x) < 2 or len(y) < 2:
        return np.nan, np.nan
    f = np.var(x, ddof=1) / np.var(y, ddof=1)
    dfn = x.size - 1
    dfd = y.size - 1
    p = stat.f.cdf(f, dfn, dfd)
    return f, p

def run_pairwise_stats(df, group_col: str, value_col: str, groups, alternative: str = "two-sided"):
    rows = []
    for group_a, group_b in itertools.combinations(groups, 2):
        x = df.loc[df[group_col] == group_a, value_col]
        y = df.loc[df[group_col] == group_b, value_col]
        if x.empty or y.empty:
            continue
        f_stat, f_pval = f_test(x, y)
        if np.isnan(f_pval):
            t_stat = t_p = mw_u = mw_p = np.nan
        else:
            equal_var = not ((f_pval < 0.025) or (f_pval > 0.975))
            t_stat, t_p = stat.ttest_ind(a=x, b=y, equal_var=equal_var, nan_policy='omit')
            mw_u, mw_p = stat.mannwhitneyu(x, y, alternative=alternative, method='auto')
        rows.append({
            "group_a": group_a, "group_b": group_b,
            "f_stat": f_stat, "f_pval": f_pval,
            "t_stat": t_stat, "t_pval": t_p,
            "mw_u": mw_u, "mw_pval": mw_p
        })
    return pd.DataFrame(rows)

def finish_axis(ax):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(True)
    ax.spines['left'].set_visible(True)
    ax.spines['bottom'].set_linewidth(0.5)
    ax.spines['left'].set_linewidth(0.5)
    plt.setp(ax.patches, linewidth=0.5, edgecolor='black')
    return ax

def savefig(fig, output_path: Path):
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, bbox_inches="tight")
