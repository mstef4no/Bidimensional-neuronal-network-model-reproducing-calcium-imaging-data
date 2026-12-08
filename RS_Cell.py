"""Regular spiking (RS) pyramidal neuron, single compartment (Pospischil et al. 2008, Fig 2a).
Author: Mattia Stefano (2024)."""
from neuron import h


class RS_CELL:
    def __init__(self):
        self.soma = h.Section(name="soma", cell=self)
        self.initsoma()

    def initsoma(self):
        soma = self.soma
        soma.nseg = 1
        soma.diam = 61.4
        soma.L = 61.4
        soma.cm = 1
        soma.Ra = 100

        soma.insert("hhers")              # Na, delayed-rectifier K and M currents
        soma.ek_hhers = -90               # K+ reversal potential (mV)
        soma.ena_hhers = 50               # Na+ reversal potential (mV)
        soma.gnabar_hhers = 0.056         # Na conductance (S/cm2)
        soma.gkdrbar_hhers = 0.006        # K conductance (S/cm2)
        soma.vt_hhers = -56.2             # spike threshold parameter V_T (mV)
        soma.taumax_hhers = 608           # M current, tau_max (ms)
        soma.gmbar_hhers = 7.5 * 1e-5     # M current conductance (S/cm2)

        soma.insert("pas")
        soma.e_pas = -70.3
        soma.g_pas = 2.05 * 1e-5
