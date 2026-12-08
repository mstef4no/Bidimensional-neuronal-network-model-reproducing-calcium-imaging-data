"""Fast spiking (FS) inhibitory interneuron, single compartment (Pospischil et al. 2008).
Author: Mattia Stefano (2024)."""
from neuron import h


class INFS:
    def __init__(self):
        self.soma = h.Section(name="soma", cell=self)
        self.initsoma()

    def initsoma(self):
        soma = self.soma
        soma.nseg = 1
        soma.diam = 56.9
        soma.L = 56.9
        soma.cm = 1
        soma.Ra = 100

        soma.insert("hhers")              # Na, delayed-rectifier K and M currents
        soma.ek_hhers = -90               # K+ reversal potential (mV)
        soma.gkdrbar_hhers = 0.0039       # K conductance (S/cm2)
        soma.ena_hhers = 50               # Na+ reversal potential (mV)
        soma.gnabar_hhers = 0.058         # Na conductance (S/cm2)
        soma.vt_hhers = -57.9             # spike threshold parameter V_T (mV)
        soma.gmbar_hhers = 7.87 * 1e-5    # M current conductance (S/cm2)
        soma.taumax_hhers = 502           # M current, tau_max (ms)

        soma.insert("pas")
        soma.e_pas = -70.4
        soma.g_pas = 3.8 * 1e-5
