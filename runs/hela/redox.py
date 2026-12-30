"""LDH equilibrium and an independent Peredox observation model.

The equilibrium constant is for lactate + NAD⁺ ⇌ pyruvate + NADH + H⁺.
This is the *free* cytosolic redox ratio. It is not an assay of total NAD.
"""
from math import isfinite


def apparent_equilibrium(ph=7.2, temperature_c=35.):
    """[NADH]/[NAD+] per unit [lactate]/[pyruvate], buffered pH.

    Mongeon et al., https://doi.org/10.1089/ars.2015.6593, use 8.66e-12 M
    at 35 °C, ionic strength 0.16. Extrapolate the 25–35 °C ratio measured
    for their protein calibration (I=0.15) only for a sensitivity analysis.
    """
    q10=8.59/4.62
    return 8.66e-12 * q10**((temperature_c-35.)/10.) * 10.**ph


def peredox_ps(ratio):
    """Borrowed 35 °C, two-photon purified protein lifetime in ps.

    2018 reanalysis of the Mongeon sensor data, Methods, conversion of
    signal to cytosolic NADH/NAD+, https://doi.org/10.1152/ajpgi.00093.2017.
    The readout is conditional on applicability to the imaging procedure.
    """
    if not isfinite(ratio) or ratio < 0.:
        raise ValueError("Expected a finite nonnegative NADH/NAD+ ratio")
    return 2343. - 816. / (1. + (ratio / (.00017 * 20.4))**1.774)
