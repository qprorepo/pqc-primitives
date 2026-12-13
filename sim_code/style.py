import os
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
plt.style.use("ggplot")
rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "legend.fontsize": 7, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.facecolor": "#f2f2f2", "figure.dpi": 100, "savefig.dpi": 300,
    "mathtext.fontset": "dejavusans", "axes.grid": True, "grid.color": "white",
    "grid.linewidth": 0.8, "legend.framealpha": 0.9,
})
C = ["#E24A33","#348ABD","#988ED5","#777777","#FBC15E","#8EBA42","#FFB5B8","#0b7a75"]
def label(ax, s, dx=-0.13, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")
OUT_DIR = os.environ.get("PQC_FIG_OUT", "out")   # default: ./out (created on demand)


def save(fig, name):
    os.makedirs(OUT_DIR, exist_ok=True)
    fig.savefig(os.path.join(OUT_DIR, f"{name}.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT_DIR, f"{name}.pdf"), bbox_inches="tight")
    plt.close(fig)
