NEURON {
    SUFFIX kslow
    NONSPECIFIC_CURRENT ik
    RANGE gbar, tau, vh, kk, ek, ik, w
}

UNITS {
    (mV) = (millivolt)
    (mA) = (milliamp)
    (S)  = (siemens)
}

PARAMETER {
    gbar = 0     (S/cm2)
    tau  = 3000  (ms)
    vh   = -20   (mV)
    kk   = 5     (mV)
    ek   = -90   (mV)
}

ASSIGNED {
    v  (mV)
    ik (mA/cm2)
}

STATE { w }

INITIAL { w = 0 }

BREAKPOINT {
    SOLVE states METHOD cnexp
    ik = gbar * w * (v - ek)
}

DERIVATIVE states {
    w' = (1 / (1 + exp(-(v - vh) / kk)) - w) / tau
}
