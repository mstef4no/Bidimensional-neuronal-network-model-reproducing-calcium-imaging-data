"""Calibration of the synaptic weights (writes weights.json).

For each target cell type (IB, RS, FS) the cell is held at -52 mV by a constant current, with
Na channels blocked, and a single presynaptic event is delivered through an AMPA, NMDA or GABA
synapse of small conductance (0.1 nS, linear regime). The peak amplitude (mV) and the area
(mV*ms) of the postsynaptic potential per unit conductance (1 uS) are stored in weights.json and
used by network_model.synaptic_weights() to set the AMPA, NMDA and GABA weights.
The slow drift of the membrane potential is removed by subtracting the trace of the same cell
without the event.

Usage: python calibrate_weights.py
"""
import json
import os

import numpy as np
from neuron import h

from ecc_IB import PYRS
from ini_IFS import INFS
from RS_Cell import RS_CELL
from network_model import TAU_AMPA, TAU_NMDA, TAU_GABA, vreve, vrevi

h.load_file("stdrun.hoc")

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = {"IB": PYRS, "RS": RS_CELL, "FS": INFS}
V_REF = -52.0        # holding potential (mV)
W_TEST = 1e-4        # test conductance (uS)


def block_na(soma):
    for mech in ("hh2", "hhers"):
        if h.ismembrane(mech, sec=soma):
            setattr(soma, f"gnabar_{mech}", 0.0)


def steady_state_v(cls, I_nA, t=800.0):
    c = cls()
    block_na(c.soma)
    cl = h.IClamp(c.soma(0.5))
    cl.delay, cl.dur, cl.amp = 0, 1e9, I_nA
    h.dt = 0.025
    h.finitialize(-70)
    h.continuerun(t)
    return c.soma(0.5).v


def holding_current(cls, v_target, tol=0.05):
    """Bisection on the constant current (nA) that holds the cell at v_target (Na blocked)."""
    lo, hi = -5.0, 5.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        v = steady_state_v(cls, mid)
        if abs(v - v_target) < tol:
            return mid
        lo, hi = (mid, hi) if v < v_target else (lo, mid)
    raise RuntimeError(f"holding current not found for {cls.__name__}")


def psp(cls, synapses, I_hold, T_ev=1000.0, T_end=700.0):
    """Membrane potential of a new cell receiving one event at T_ev through the given synapses
    [(type, weight_uS, e_rev)]; returns time (ms) and voltage (mV)."""
    c = cls()
    seg = c.soma(0.5)
    block_na(c.soma)
    cl = h.IClamp(seg)
    cl.delay, cl.dur, cl.amp = 0, 1e9, I_hold
    ev = h.NetStim()
    ev.number, ev.start, ev.noise = 1, T_ev, 0
    keep = [c, cl, ev]
    for kind, w, e in synapses:
        if kind == "NMDA":
            syn, (t1, t2) = h.Exp2SynM_NMDA(seg), TAU_NMDA
        else:
            syn, (t1, t2) = h.Exp2SynM(seg), (TAU_AMPA if kind == "AMPA" else TAU_GABA)
        syn.tau1, syn.tau2, syn.e, syn.dd, syn.taud = t1, t2, e, 0.8, 10000
        nc = h.NetCon(ev, syn)
        nc.delay, nc.weight[0] = 0, w
        keep += [syn, nc]
    vv, tt = h.Vector(), h.Vector()
    vv.record(seg._ref_v)
    tt.record(h._ref_t)
    h.dt = 0.025
    h.finitialize(-70)
    h.continuerun(T_ev + T_end)
    return np.array(tt.to_python()), np.array(vv.to_python())


def unitary_responses(name, T_ev=1000.0):
    cls = CELLS[name]
    I_hold = holding_current(cls, V_REF)
    t, v0 = psp(cls, [], I_hold)                       # control trace, no event
    out = {"I_hold_nA": I_hold}
    for kind, e in (("AMPA", vreve), ("NMDA", vreve), ("GABA", vrevi)):
        t, v = psp(cls, [(kind, W_TEST, e)], I_hold)
        m = t >= T_ev
        dv = (v - v0)[m]
        amp = dv.min() if kind == "GABA" else dv.max()
        area = float(np.sum(0.5 * (dv[1:] + dv[:-1]) * np.diff(t[m])))
        out[kind] = [float(amp) / W_TEST, area / W_TEST]   # mV/uS, mV*ms/uS
    return out


if __name__ == "__main__":
    res = {name: unitary_responses(name) for name in ("IB", "RS", "FS")}
    json.dump({"V_ref_mV": V_REF,
               "unitary_responses": {k: {s: v[s] for s in ("AMPA", "NMDA", "GABA")} for k, v in res.items()},
               "holding_current_nA": {k: v["I_hold_nA"] for k, v in res.items()}},
              open(os.path.join(HERE, "weights.json"), "w"), indent=1)
    for k, v in res.items():
        print(k, {s: v[s] for s in ("AMPA", "NMDA", "GABA")})
