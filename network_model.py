"""Network model of a dissociated neuronal culture (Stefano, Loppini et al., PLOS ONE).
Derived from Test_9_p2b.py (M. Stefano).

100 single-compartment Hodgkin-Huxley neurons on a unit square: 80 excitatory (16 intrinsically
bursting, IB, and 64 regular spiking, RS) and 20 fast spiking (FS) inhibitory interneurons.
Connection probability P(r) = p_XY * exp(-r^2 / (2 sigma^2)), with p_EE = 0.1, p_EI = 0.3,
p_II = 0.2, p_IE = 0.4. Every excitatory connection has an AMPA and an NMDA synapse, every
inhibitory connection a GABA-A synapse, all with short-term depression (Exp2SynM, Exp2SynM_NMDA).

Synaptic weights (peak conductances, uS) are set from the unitary postsynaptic potentials they
produce in a target cell held at -52 mV with Na channels blocked (calibrate_weights.py,
values in weights.json):
  EPSP_AMPA = 6 mV on E cells and 6/3 mV on FS cells,   EPSP_NMDA = 2 * EPSP_AMPA,
  charge(GABA) = alpha * charge(AMPA + NMDA)            (alpha: inhibition/excitation ratio).

Each cell receives an independent Poisson spike train (25 Hz) on an AMPA synapse.

Usage:
    from network_model import NetworkModel
    res = NetworkModel(sigma=0.5, alpha=1.0, seed_conn=1, seed_noise=21)
"""
import json
import os

import numpy as np
from neuron import h
from neuron.units import mV, ms

from ecc_IB import PYRS
from ini_IFS import INFS
from RS_Cell import RS_CELL

h.load_file("stdrun.hoc")

HERE = os.path.dirname(os.path.abspath(__file__))

# synapses: (tau1, tau2) in ms, reversal potentials in mV
TAU_AMPA, TAU_NMDA, TAU_GABA = (0.2, 2.0), (4.0, 40.0), (0.1, 3.0)
vreve, vrevi = 0.0, -70.0
epsp_ampl = 6.0                     # unitary AMPA EPSP onto E cells at -52 mV (mV)
scala_FS = 1.0 / 3.0                # E->FS EPSP relative to E->E
epsp_NMDA_rel = 2.0                 # EPSP_NMDA / EPSP_AMPA
dd_E, taud_E = 0.9, 800.0           # depression of excitatory synapses: D -> dd*D, recovery (ms)
dd_I, taud_I = 0.95, 4000.0         # depression of inhibitory synapses


def synaptic_weights(alpha):
    """Peak conductances (uS) of AMPA, NMDA and GABA synapses for each target cell type."""
    unit = json.load(open(os.path.join(HERE, "weights.json")))["unitary_responses"]
    W = {}
    for tgt in ("IB", "RS", "FS"):
        (aA, arA), (aN, arN), (aG, arG) = unit[tgt]["AMPA"], unit[tgt]["NMDA"], unit[tgt]["GABA"]
        target = epsp_ampl * (scala_FS if tgt == "FS" else 1.0)
        w_ampa = target / aA
        w_nmda = epsp_NMDA_rel * target / aN
        charge_E = w_ampa * arA + w_nmda * arN
        W[tgt] = dict(AMPA=w_ampa, NMDA=w_nmda, GABA=alpha * charge_E / abs(arG))
    return W


def exc_synapses(seg, w_ampa, w_nmda, src, syn_list, nc_list):
    """AMPA + NMDA synapses of one excitatory connection."""
    for mech, (t1, t2), w in ((h.Exp2SynM, TAU_AMPA, w_ampa), (h.Exp2SynM_NMDA, TAU_NMDA, w_nmda)):
        syn = mech(seg)
        syn.tau1, syn.tau2, syn.e = t1, t2, vreve
        syn.dd, syn.taud = dd_E, taud_E
        nc_list.append(h.NetCon(src.soma(0.5)._ref_v, syn, 0, 0, w, sec=src.soma))
        syn_list.append(syn)


def inh_synapse(seg, w, src, syn_list, nc_list):
    """GABA-A synapse of one inhibitory connection."""
    syn = h.Exp2SynM(seg)
    syn.tau1, syn.tau2, syn.e = TAU_GABA[0], TAU_GABA[1], vrevi
    syn.dd, syn.taud = dd_I, taud_I
    nc_list.append(h.NetCon(src.soma(0.5)._ref_v, syn, 0, 0, w, sec=src.soma))
    syn_list.append(syn)


def NetworkModel(sigma, alpha, seed_conn=1, seed_noise=21, stim_dur=121000.0):
    """Builds and simulates the network for stim_dur ms. Returns the spike times (ms) of every cell
    (IB cells first, then RS, then FS) and the cell types."""
    rng = np.random.default_rng(seed_conn)

    N_tot = 100
    p_ecc, p_ini = 0.8, 0.2             # fractions of excitatory and inhibitory cells
    N_ecc = int(N_tot * p_ecc)
    p_ecc_IB = 0.2                      # fraction of IB cells among the excitatory ones
    N_ecc_IB = int(N_ecc * p_ecc_IB)
    N_ini = int(N_tot * p_ini)
    cell_type = np.array(["IB"] * N_ecc_IB + ["RS"] * (N_ecc - N_ecc_IB) + ["FS"] * N_ini)

    p_EE, p_EI, p_II, p_IE = 0.1, 0.3, 0.2, 0.4
    W = synaptic_weights(alpha)

    # coordinates
    XEcc, YEcc = rng.random(N_ecc), rng.random(N_ecc)
    XIni, YIni = rng.random(N_ini), rng.random(N_ini)

    # cells: the first N_ecc_IB excitatory cells are IB, the others RS
    EccCellsList = [PYRS() for _ in range(N_ecc_IB)] + [RS_CELL() for _ in range(N_ecc_IB, N_ecc)]
    IniCellsList = [INFS() for _ in range(N_ini)]

    # slow potassium current in IB and RS cells
    for k, c in enumerate(EccCellsList):
        c.soma.insert("kslow")
        for seg in c.soma:
            seg.kslow.gbar = 3e-3                            # S/cm2
            seg.kslow.tau = 4000.0                           # ms
            seg.kslow.ek = -100.0 if k < N_ecc_IB else -90.0

    arr_ecc = np.arange(N_ecc)
    arr_ini = np.arange(N_ini)
    syn_E, netcons_E, syn_I, netcons_I = [], [], [], []

    # excitatory connections: E -> E and E -> I
    for i in range(N_ecc):
        xS, yS = XEcc[i], YEcc[i]
        new_ecc = arr_ecc[arr_ecc != i]
        PGaussEE = p_EE * np.exp(-((xS - XEcc[new_ecc]) ** 2 + (yS - YEcc[new_ecc]) ** 2) / (2 * sigma ** 2))
        PGaussEI = p_EI * np.exp(-((xS - XIni) ** 2 + (yS - YIni) ** 2) / (2 * sigma ** 2))
        NewArrPercEE = new_ecc[rng.random(PGaussEE.size) < PGaussEE]
        NewArrPercEI = arr_ini[rng.random(PGaussEI.size) < PGaussEI]
        for j in NewArrPercEE:
            tgt = cell_type[j]
            exc_synapses(EccCellsList[j].soma(0.5), W[tgt]["AMPA"], W[tgt]["NMDA"], EccCellsList[i], syn_E, netcons_E)
        for j in NewArrPercEI:
            exc_synapses(IniCellsList[j].soma(0.5), W["FS"]["AMPA"], W["FS"]["NMDA"], EccCellsList[i], syn_E, netcons_E)

    # inhibitory connections: I -> I and I -> E
    for i in range(N_ini):
        xS, yS = XIni[i], YIni[i]
        new_ini = arr_ini[arr_ini != i]
        PGaussII = p_II * np.exp(-((xS - XIni[new_ini]) ** 2 + (yS - YIni[new_ini]) ** 2) / (2 * sigma ** 2))
        PGaussIE = p_IE * np.exp(-((xS - XEcc) ** 2 + (yS - YEcc) ** 2) / (2 * sigma ** 2))
        NewArrPercII = new_ini[rng.random(PGaussII.size) < PGaussII]
        NewArrPercIE = arr_ecc[rng.random(PGaussIE.size) < PGaussIE]
        for j in NewArrPercII:
            inh_synapse(IniCellsList[j].soma(0.5), W["FS"]["GABA"], IniCellsList[i], syn_I, netcons_I)
        for j in NewArrPercIE:
            inh_synapse(EccCellsList[j].soma(0.5), W[cell_type[j]]["GABA"], IniCellsList[i], syn_I, netcons_I)

    # spike recording
    all_cells = EccCellsList + IniCellsList
    nc_st, NewSpikeTimes = [], []
    for c in all_cells:
        nc = h.NetCon(c.soma(0.5)._ref_v, None, sec=c.soma)
        nc.threshold = 0
        vec = h.Vector()
        nc.record(vec)
        nc_st.append(nc)
        NewSpikeTimes.append(vec)

    # background input: independent Poisson train (NetStim) on an AMPA synapse of every cell;
    # weights giving about 0.01 Hz in isolated cells, scaled by 1.2
    T_stim, stim_start = 40.0, 10.0                          # mean interval (ms) -> 25 Hz
    syn_mech_w = {"IB": 8.169e-3 * 1.2, "RS": 3.447e-3 * 1.2, "FS": 3.302e-3 * 1.2}   # uS
    arr_syn_stim, arr_nc_netstim, arr_stim = [], [], []
    for k, c in enumerate(all_cells):
        syn_stim = h.Exp2SynM(c.soma(0.5))
        syn_stim.tau1, syn_stim.tau2, syn_stim.e = TAU_AMPA[0], TAU_AMPA[1], vreve
        syn_stim.dd = 1.0
        stim = h.NetStim()
        stim.number = (stim_dur - stim_start) / T_stim + 500 / T_stim
        stim.start = stim_start
        stim.noise = 1
        stim.interval = T_stim
        stim.noiseFromRandom123(seed_noise, k, 0)
        nc_netstim = h.NetCon(stim, syn_stim)
        nc_netstim.delay = 0
        nc_netstim.weight[0] = syn_mech_w[cell_type[k]]
        arr_syn_stim.append(syn_stim)
        arr_nc_netstim.append(nc_netstim)
        arr_stim.append(stim)

    h.dt = 0.025
    h.finitialize(-70 * mV)
    h.continuerun(stim_dur * ms)

    spikes = [np.array(v.to_python()) for v in NewSpikeTimes]
    return dict(spikes=spikes, cell_type=cell_type, sigma=sigma, alpha=alpha,
                seed_conn=seed_conn, seed_noise=seed_noise, t_sim=stim_dur)
