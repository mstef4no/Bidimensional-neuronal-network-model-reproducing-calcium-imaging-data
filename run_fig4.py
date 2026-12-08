"""Runs the simulations of Fig 4: sigma = 0.2, 0.5, 1 and alpha = 0.5, 1, 3, 120 s + 1 s of initial
transient, for the network realization shown in Fig 4 (connectivity seed 1, noise seed 21) or for another
one chosen with --seed_conn and --seed_noise. Spike times are saved in results/ (one .npz file per
simulation: spike times in ms and index of the cell that fired each spike).

Usage:
    python run_fig4.py                                          # the 9 simulations of Fig 4
    python run_fig4.py --sigma 0.5 --alpha 1                    # a single simulation
    python run_fig4.py --seed_conn 2 --seed_noise 22            # another network realization
"""
import argparse
import os

import numpy as np

from network_model import NetworkModel

SIGMA = [0.2, 0.5, 1.0]
ALPHA = [0.5, 1.0, 3.0]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")


def run(sigma, alpha, seed_conn=1, seed_noise=21):
    res = NetworkModel(sigma, alpha, seed_conn=seed_conn, seed_noise=seed_noise)
    times = np.concatenate(res["spikes"])
    cells = np.concatenate([np.full(len(s), k) for k, s in enumerate(res["spikes"])])
    name = os.path.join(OUT, f"spikes_sigma{sigma:g}_alpha{alpha:g}_conn{seed_conn}_noise{seed_noise}.npz")
    np.savez(name, times=times, cells=cells, cell_type=res["cell_type"], sigma=sigma, alpha=alpha,
             seed_conn=seed_conn, seed_noise=seed_noise, t_sim=res["t_sim"])
    print(f"sigma = {sigma:g}, alpha = {alpha:g}, seeds {seed_conn}/{seed_noise}: {times.size} spikes -> {name}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sigma", type=float)
    ap.add_argument("--alpha", type=float)
    ap.add_argument("--seed_conn", type=int, nargs="+", default=[1])
    ap.add_argument("--seed_noise", type=int, nargs="+", default=[21])
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    sigmas = [a.sigma] if a.sigma is not None else SIGMA
    alphas = [a.alpha] if a.alpha is not None else ALPHA
    for s in sigmas:
        for al in alphas:
            for c in a.seed_conn:
                for n in a.seed_noise:
                    run(s, al, c, n)
