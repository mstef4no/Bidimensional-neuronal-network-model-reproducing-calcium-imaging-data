"""Raster plots of Fig 4 from the simulations saved by run_fig4.py (time window 10-50 s; network
realization of Fig 4: connectivity seed 1, noise seed 21).
Columns: sigma = 0.2, 0.5, 1; rows: alpha = 0.5, 1, 3. Neurons are ordered as in the network
(IB 0-15, RS 16-79, FS 80-99). Writes fig4.pdf and fig4.png.

Usage: python plot_fig4.py
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

HERE = os.path.dirname(os.path.abspath(__file__))
SIGMA = [0.2, 0.5, 1.0]
ALPHA = [0.5, 1.0, 3.0]
T0, T1 = 10.0, 50.0
BASE_COL = {0.5: "#d62a2a", 1.0: "#1f9ed1", 3.0: "#2338b8"}   # color by alpha
SHADE = {0.2: 0.5, 0.5: 0.75, 1.0: 1.0}                       # fraction of full color by sigma
GROUPS = [("IB", 0, 15), ("RS", 16, 79), ("FS", 80, 99)]

plt.rcParams.update({"font.family": "Arial", "font.size": 10, "axes.titlesize": 12, "axes.labelsize": 12,
                     "pdf.fonttype": 42})


def color(alpha, sigma):
    c, f = np.array(to_rgb(BASE_COL[alpha])), SHADE[sigma]
    return tuple(f * c + (1 - f) * np.ones(3))


if __name__ == "__main__":
    fig, axes = plt.subplots(3, 3, figsize=(7.5, 6.0), sharex=True, sharey=True)
    for i, a in enumerate(ALPHA):
        for j, s in enumerate(SIGMA):
            ax = axes[i, j]
            z = np.load(os.path.join(HERE, "results", f"spikes_sigma{s:g}_alpha{a:g}_conn1_noise21.npz"))
            t, k = z["times"] / 1000.0, z["cells"]
            m = (t >= T0) & (t <= T1)
            for y in (15.5, 79.5):
                ax.axhline(y, color="#6f7580", lw=1.0, dashes=(6, 3), zorder=1)
            ax.plot(t[m], k[m], ls="", marker="o", ms=1.2, mew=0, color=color(a, s), rasterized=True, zorder=2)
            ax.set_xlim(T0, T1)
            ax.set_ylim(-1, z["cell_type"].size)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            if i == 0:
                ax.set_title(f"σ = {s:g}")
            if i == 2:
                ax.set_xlabel("time (s)")
            if j == 0:
                ax.set_ylabel(f"α = {a:g}")
    axes[0, 0].set_yticks([(g0 + g1) / 2 for _, g0, g1 in GROUPS], [g for g, *_ in GROUPS])
    axes[0, 0].set_xticks([10, 20, 30, 40, 50])
    for ax in axes.flat:
        ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"fig4.{ext}"), dpi=300)
    print("fig4.pdf, fig4.png")
