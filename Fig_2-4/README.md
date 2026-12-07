# Network model – Fig 4

Code to reproduce the simulations and the raster plots of Fig 4 of

> M. Stefano, A. Loppini et al., *Excitation/inhibition imbalance and altered network dynamics in neuronal cultures from an Alzheimer's disease mouse model*, PLOS ONE.

The model is a network of 100 single-compartment Hodgkin-Huxley neurons implemented in NEURON + Python. There are 80 excitatory cells, 16 intrinsically bursting (IB) and 64 regular spiking (RS), and 20 fast spiking (FS) interneurons, with Gaussian distance-dependent connectivity of width σ. The excitation/inhibition balance is set by α, the ratio of inhibitory to excitatory synaptic charge. Equations and parameters are given in Materials and Methods and in the Appendix of the paper.

## Requirements

- Python ≥ 3.9
- NEURON ≥ 8.2 (tested with 9.0.1), numpy, scipy, matplotlib

```
pip install -r requirements.txt
```

## Usage

1. Compile the NEURON mechanisms. This creates `arm64/` or `x86_64/`, which NEURON loads automatically when the scripts are run from this folder:
   ```
   nrnivmodl mechanisms
   ```
2. Run the 9 simulations of Fig 4: σ = 0.2, 0.5, 1 and α = 0.5, 1, 3, with connectivity seed 1, noise seed 21 and 120 s + 1 s of transient. Each takes a few minutes. The spike times are saved in `results/`.
   ```
   python run_fig4.py
   python run_fig4.py --sigma 0.5 --alpha 1     # single simulation
   ```
   Other network realizations can be simulated with `--seed_conn` and `--seed_noise` (e.g. `python run_fig4.py --seed_conn 2 --seed_noise 22`).
3. Plot the raster plots (10–50 s), written to `fig4.pdf` and `fig4.png`:
   ```
   python plot_fig4.py
   ```
4. Post-analysis of the same simulations: calcium traces of every cell, mean calcium trace, pairwise calcium correlations, global synchronization index SI, inter-spike intervals and their coefficient of variation CV (use `--seed_conn` and `--seed_noise` for another realization).
   ```
   python post_analysis.py
   ```
   Output:
   - `results/post_analysis.json`: mean correlation, SI and mean CV of every simulation;
   - `results/calcium_*.npz`: mean calcium trace and pairwise correlation coefficients of every simulation;
   - `fig4_calcium.pdf/png`: mean calcium traces, normalized to their maximum in 10–50 s (as in Fig 4);
   - `fig5_return_maps.pdf/png` and `fig5_CV.pdf/png`: ISI return maps and CV distributions (as in Fig 5);
   - `fig6_correlations.pdf/png`: distributions of the pairwise calcium correlation coefficients (as in Fig 6).

   The figures show a single network realization. Figs 5 and 6 and Table 2 of the paper pool or average 10 realizations (`seed_conn` = 1–5 × `seed_noise` = 21, 22), so the distributions and mean values obtained here are similar but not identical to the published ones (e.g. mean r = 0.70 at σ = 0.5, α = 1, against 0.65 in Table 2).

`weights.json` contains the calibration of the synaptic weights and is included in the repository. To recompute it:
```
python calibrate_weights.py
```

## Files

| File | Content |
| --- | --- |
| `network_model.py` | Network construction and simulation: `NetworkModel(sigma, alpha, seed_conn, seed_noise)` |
| `RS_Cell.py`, `ecc_IB.py`, `ini_IFS.py` | Single-cell models (RS, IB, FS; Pospischil et al. 2008) |
| `calibrate_weights.py` | Unitary postsynaptic responses of each cell type at −52 mV (Na blocked), written to `weights.json` |
| `weights.json` | Calibration used by `network_model.py` |
| `run_fig4.py` | Simulations of Fig 4 |
| `plot_fig4.py` | Raster plots of Fig 4 |
| `post_analysis.py` | Calcium traces, mean calcium trace, calcium correlations, synchronization index SI, ISI and CV (Eqs. 17–22 of the paper); plots of Figs 4 (calcium), 5 and 6 |
| `mechanisms/` | NEURON mechanisms: Na/K (`HH_traub.mod`, `HH_L23ers.mod`), M current (`IM_cortex.mod`), L-type Ca²⁺ (`IL_gutnick.mod`), slow K⁺ (`kslow.mod`), AMPA/GABA-A and NMDA synapses with short-term depression (`exp2synmod.mod`, `SynPlast_nmda.mod`) |

## Model details

- **Connectivity.** Each pair of cells is connected with probability P_XY exp(−r²/2σ²), with P_EE = 0.1, P_EI = 0.3, P_II = 0.2 and P_IE = 0.4, on a unit square.
- **Synapses.** Each excitatory connection has an AMPA and an NMDA synapse; each inhibitory connection has a GABA-A synapse. All synapses are double-exponential, with short-term depression (D → βD at each spike, recovery with time constant τ_D):
  - excitatory: β = 0.9, τ_D = 0.8 s;
  - inhibitory: β = 0.95, τ_D = 4 s.
- **Weights.** The weights are set from the unitary responses at −52 mV:
  - AMPA EPSP of 6 mV on E cells and 2 mV on FS cells;
  - NMDA EPSP equal to twice the AMPA EPSP;
  - inhibitory charge equal to α times the excitatory (AMPA + NMDA) charge.
- **Slow potassium current** in IB and RS cells: ḡ = 3 mS/cm², τ = 4 s.
- **Background input.** Each cell receives an independent 25 Hz Poisson train on an AMPA synapse. Its weight is the one that makes an isolated cell fire at about 0.01 Hz, scaled by 1.2.
- **Integration.** dt = 0.025 ms.

## Data

The experimental calcium imaging data of Fig 2 are in **[to complete]**.
