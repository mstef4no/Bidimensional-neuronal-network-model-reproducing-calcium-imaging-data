"""Intrinsically bursting (IB) pyramidal neuron, single compartment (Pospischil et al. 2008).
Author: Mattia Stefano (2024)."""
from neuron import h


class PYRS:
    def __init__(self):
        self.soma = h.Section(name="soma", cell=self)
        self.initsoma()

    def initsoma(self):
        soma = self.soma
        soma.nseg = 1
        soma.diam = 96
        soma.L = 96
        soma.cm = 1
        soma.Ra = 100

        soma.insert("hh2")                # Na and delayed-rectifier K currents
        soma.ek_hh2 = -100                # K+ reversal potential (mV)
        soma.ena_hh2 = 50                 # Na+ reversal potential (mV)
        soma.gnabar_hh2 = 0.05            # Na conductance (S/cm2)
        soma.gkbar_hh2 = 0.005            # K conductance (S/cm2)
        soma.vtraub_hh2 = -55             # spike threshold parameter V_T (mV)

        soma.insert("pas")
        soma.e_pas = -85
        soma.g_pas = 1e-5

        soma.insert("im")                 # M current
        soma.gkbar_im = 3e-5
        soma.tauM_im = 608

        soma.insert("ical")               # high-threshold L-type Ca2+ current
        soma.gcabar_ical = 2e-4
