"""Post-analysis of the simulations saved by run_fig4.py: calcium traces of every cell, mean calcium
trace, pairwise correlation coefficients of the calcium traces and global synchronization index SI.
Derived from Test_9_corr_2.py and from the phase synchronization code of M. Stefano.

Calcium (Eqs. 17-18 of the paper): spike counts in 10 ms bins convolved with
  k(t) = A exp(-t/tau_off) (1 - exp(-t/tau_on)),  A = 1, tau_on = 10 ms, tau_off = 500 ms,
plus Gaussian white noise (SD 0.02) on every sample; the first second is discarded.
Correlation (Eq. 19): Pearson coefficient between the calcium traces of every pair of cells.
SI (Eqs. 20-22; Eisenman et al. 2015): phase of each neuron on a 1 ms grid,
  phi(t) = 2 pi n + 2 pi (t - t_n)/(t_n+1 - t_n),  t in [t_n, t_n+1],
  SM_jk = | < exp(i [phi_j(t) - phi_k(t)]) >_t |  (average over the times where both phases are defined),
  SI = (lambda_max - 1)/(M - 1),  lambda_max: largest eigenvalue of SM, M: neurons with at least 2 spikes.

ISI and CV (Fig 5): inter-spike intervals of every neuron after the first second; CV_i = SD(ISI_i)/mean(ISI_i)
for neurons with at least 2 intervals.

The analysis uses one network realization for each (sigma, alpha), by default that of Fig 4 (connectivity
seed 1, noise seed 21). Figs 5 and 6 of the paper pool 10 realizations (connectivity seeds 1-5 x noise seeds
21, 22), so the plots of a single realization are similar but not identical to the published ones.

Usage: python post_analysis.py [--seed_conn 1 --seed_noise 21]
Writes results/post_analysis.json (mean r, SI and mean CV of every simulation), results/calcium_*.npz (time,
mean calcium trace, pairwise correlation coefficients) and the figures
  fig4_calcium.pdf/png        mean calcium traces, normalized to their maximum in 10-50 s;
  fig5_return_maps.pdf/png    ISI return maps (ISI_n+1 vs ISI_n, log axes, colour = point density);
  fig5_CV.pdf/png             distributions of the ISI coefficient of variation;
  fig6_correlations.pdf/png   distributions of the pairwise calcium correlation coefficients (normalized to the peak).
"""
import argparse
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import fftconvolve
from scipy.stats import gaussian_kde

from plot_fig4 import SIGMA, ALPHA, color

HERE = os.path.dirname(os.path.abspath(__file__))
t_cut = 1000.0                                  # ms discarded at the beginning
dt_ca = 10.0                                    # ms, sampling of the calcium traces
tcaon, tcaoff, Aca, std_cnoise = 10.0, 500.0, 1.0, 0.02
dt_phase = 1.0                                  # ms, time step of the spike phases


def CalciumTraces(spike_list, T, seed):
    """Calcium trace of every cell (rows) sampled every dt_ca ms, from t_cut to T."""
    edges = np.arange(0, T + dt_ca, dt_ca)
    z = np.array([np.histogram(s, bins=edges)[0] for s in spike_list], dtype=float)   # spikes per bin
    t_calcio = np.arange(0, 6 * tcaoff, dt_ca)
    y = Aca * np.exp(-t_calcio / tcaoff) * (1 - np.exp(-t_calcio / tcaon))            # calcium kernel
    ConvolArr = fftconvolve(z, y[None, :], axes=1)[:, :z.shape[1]]
    ConvolArr += std_cnoise * np.random.default_rng(seed).standard_normal(ConvolArr.shape)
    keep = edges[:-1] >= t_cut
    return edges[:-1][keep], ConvolArr[:, keep]


def CalciumCorrelations(ConvolArr):
    """Pearson correlation coefficients of all pairs of calcium traces (upper triangle)."""
    Res = np.corrcoef(ConvolArr)
    return Res[np.triu_indices_from(Res, 1)]


def get_phase_spikes(spikes, tfinal):
    """Spike phase on a dt_phase grid from t_cut to tfinal; zero where it is not defined
    (before the first and after the last spike)."""
    t = np.arange(t_cut, tfinal, dt_phase)
    phase = np.zeros(t.size, complex)
    defined = np.zeros(t.size, bool)
    s = spikes[spikes >= t_cut]
    if s.size >= 2:
        k = np.searchsorted(s, t, side="right") - 1                 # index of the previous spike
        ok = (k >= 0) & (k < s.size - 1)
        kk = k[ok]
        phase[ok] = np.exp(1j * (2 * np.pi * kk + 2 * np.pi * (t[ok] - s[kk]) / (s[kk + 1] - s[kk])))
        defined[ok] = True
    return phase, defined


def calc_phase_sync_matrix(spike_list, tfinal):
    """Phase synchronization matrix SM of the neurons with at least 2 spikes."""
    Z, D = zip(*[get_phase_spikes(s, tfinal) for s in spike_list])
    Z, D = np.array(Z), np.array(D)
    active = D.any(axis=1)
    Z, D = Z[active], D[active].astype(float)
    n = D @ D.T                                                       # common samples of each pair
    SM = np.abs(Z @ Z.conj().T) / np.maximum(n, 1)
    SM[n == 0] = 0.0
    np.fill_diagonal(SM, 1.0)
    return SM


def calc_global_sync(spike_list, tfinal):
    SM = calc_phase_sync_matrix(spike_list, tfinal)
    M = SM.shape[0]
    return float((np.linalg.eigvalsh(SM).max() - 1) / (M - 1))


def ISI_CV(spike_list):
    """Inter-spike intervals (s) of every neuron after t_cut and CV of the neurons with >= 2 intervals."""
    ISI, CV = [], []
    for s in spike_list:
        d = np.diff(s[s >= t_cut]) / 1000.0
        if d.size >= 2:
            ISI.append(d)
            CV.append(d.std() / d.mean())
    return ISI, np.array(CV)


def grid(figsize):
    plt.rcParams["mathtext.default"] = "regular"
    fig, axes = plt.subplots(3, 3, figsize=figsize, sharex=True, sharey=True)
    for ax in axes.flat:
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    for j, s in enumerate(SIGMA):
        axes[0, j].set_title(f"σ = {s:g}")
    for i, a in enumerate(ALPHA):
        axes[i, 0].annotate(f"α = {a:g}", xy=(-0.42, 0.5), xycoords="axes fraction", rotation=90,
                            ha="center", va="center", fontsize=12)
    return fig, axes


def save(fig, name):
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"{name}.{ext}"), dpi=300)
    plt.close(fig)


def plot_calcium(data):
    """Mean calcium traces, normalized to their maximum in 10-50 s."""
    fig, axes = grid((7.5, 4.0))
    for (i, j), d in data.items():
        ax = axes[i, j]
        t, y = d["t"] / 1000.0, d["mean_calcium"]
        w = (t >= 10) & (t <= 50)
        ax.plot(t[w], y[w] / y[w].max(), color=color(ALPHA[i], SIGMA[j]), lw=0.8)
        ax.set_xlim(10, 50)
        ax.set_ylim(-0.08, 1.1)
        ax.set_yticks([0, 1])
        if i == 2:
            ax.set_xlabel("time (s)")
        if j == 0:
            ax.set_ylabel("Ca$^{2+}$")
    save(fig, "fig4_calcium")


def plot_return_maps(data):
    bx = np.logspace(-3, 2, 81)
    fig, axes = grid((7.0, 7.0))
    for (i, j), d in data.items():
        x = np.concatenate([v[:-1] for v in d["ISI"]])
        y = np.concatenate([v[1:] for v in d["ISI"]])
        H, ex, ey = np.histogram2d(x, y, bins=[bx, bx])
        ix = np.clip(np.digitize(x, ex) - 1, 0, 79)
        iy = np.clip(np.digitize(y, ey) - 1, 0, 79)
        dens = np.log10(np.maximum(H[ix, iy], 1)) / np.log10(max(H.max(), 2))     # log density, normalized
        o = np.argsort(dens)                                                       # densest points on top
        ax = axes[i, j]
        ax.scatter(x[o], y[o], c=dens[o], s=0.6, cmap="viridis", vmin=0, vmax=1, rasterized=True, linewidths=0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e-3, 1e2)
        ax.set_ylim(1e-3, 1e2)
        if i == 2:
            ax.set_xlabel("ISI$_n$ (s)")
        if j == 0:
            ax.set_ylabel("ISI$_{n+1}$ (s)")
    save(fig, "fig5_return_maps")


def plot_cv(data):
    bins = np.arange(0, 9.0001, 0.25)
    cb = 0.5 * (bins[1:] + bins[:-1])
    xg = np.linspace(0, 9, 400)
    fig, axes = grid((7.5, 6.0))
    for (i, j), d in data.items():
        cv = d["CV"]
        c = np.array(color(ALPHA[i], SIGMA[j]))
        h, _ = np.histogram(cv, bins=bins, density=True)
        ax = axes[i, j]
        ax.fill_between(cb, h, step="mid", color=tuple(0.5 * c + 0.5), lw=0)
        ax.step(cb, h, where="mid", color=tuple(c), lw=0.9)
        ax.plot(xg, gaussian_kde(cv)(xg), color="#1b2230", lw=0.8)
        ax.axvline(1, color="#8a919c", lw=0.8, ls=(0, (1, 1.5)))
        ax.set_xlim(0, 9)
        ax.set_ylim(0, 1.05)
        ax.set_xticks([0, 3, 6, 9])
        ax.set_yticks([0, 0.5, 1])
        if i == 2:
            ax.set_xlabel("CV")
        if j == 0:
            ax.set_ylabel("density")
    save(fig, "fig5_CV")


def plot_correlations(data):
    bins = np.arange(-0.75, 1.0 + 1e-9, 0.02)
    cb = 0.5 * (bins[1:] + bins[:-1])
    fig, axes = grid((7.5, 5.5))
    for (i, j), d in data.items():
        r = d["r"][np.isfinite(d["r"])]
        c = np.array(color(ALPHA[i], SIGMA[j]))
        h, _ = np.histogram(r, bins)
        h = h / h.max()
        ax = axes[i, j]
        ax.fill_between(cb, h, step="mid", color=tuple(0.5 * c + 0.5), lw=0)
        ax.step(cb, h, where="mid", color=tuple(c), lw=0.9)
        ax.axvline(r.mean(), color="#1b2230", lw=0.8, ls=(0, (1, 1.5)))
        ax.text(0.03, 0.95, f"$\\bar{{r}}$ = {r.mean():.2f}", transform=ax.transAxes, ha="left", va="top")
        ax.set_xlim(-0.75, 1.02)
        ax.set_ylim(0, 1.05)
        ax.set_xticks([-0.5, 0, 0.5, 1])
        ax.set_yticks([0, 0.5, 1])
        if i == 2:
            ax.set_xlabel("correlation coefficient r")
        if j == 0:
            ax.set_ylabel("norm. count")
    save(fig, "fig6_correlations")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed_conn", type=int, default=1)
    ap.add_argument("--seed_noise", type=int, default=21)
    a = ap.parse_args()
    summary, data = {}, {}
    for i, alpha in enumerate(ALPHA):
        for j, sigma in enumerate(SIGMA):
            name = f"sigma{sigma:g}_alpha{alpha:g}_conn{a.seed_conn}_noise{a.seed_noise}"
            f = os.path.join(HERE, "results", f"spikes_{name}.npz")
            if not os.path.exists(f):
                print(f"missing {f} (run run_fig4.py first)")
                continue
            z = np.load(f)
            spike_list = [z["times"][z["cells"] == k] for k in range(z["cell_type"].size)]
            T = float(z["t_sim"])
            t, ConvolArr = CalciumTraces(spike_list, T, a.seed_noise)
            MeanConvol = ConvolArr.mean(axis=0)                           # mean calcium trace
            r = CalciumCorrelations(ConvolArr)
            SI = calc_global_sync(spike_list, T)
            ISI, CV = ISI_CV(spike_list)
            np.savez(os.path.join(HERE, "results", f"calcium_{name}.npz"), t_ms=t, mean_calcium=MeanConvol, r=r)
            summary[name] = dict(sigma=sigma, alpha=alpha, seed_conn=a.seed_conn, seed_noise=a.seed_noise,
                                 mean_r=float(np.nanmean(r)), SI=SI, mean_CV=float(CV.mean()))
            print(f"{name}: mean r = {summary[name]['mean_r']:.3f}, SI = {SI:.3f}, mean CV = {CV.mean():.2f}")
            data[(i, j)] = dict(t=t, mean_calcium=MeanConvol, r=r, ISI=ISI, CV=CV)
    json.dump(summary, open(os.path.join(HERE, "results", "post_analysis.json"), "w"), indent=1)
    plot_calcium(data)
    plot_return_maps(data)
    plot_cv(data)
    plot_correlations(data)
