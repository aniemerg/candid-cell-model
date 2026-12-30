"""A transient oxygen signal for the 20% to 1% step in HeLa cells.

Bagnall et al., JBC 2014 doi:10.1074/jbc.M113.500405, Figs 3A & 4D.
Two-state HIF–PHD reporter model, median fitted parameters from transient
HIF-1α-EGFP in transfected HeLa cells. The driver is a transferred signal
shape, in the paper's arbitrary fluorescence units. It does not calibrate
an endogenous copy number or quantify hydroxylation oxygen consumption.

This is a one-way input, separate from the SC03 HIF2A recognition
example. Nonlinear hydroxylation removes HIF while retaining the PHD
activity. PHD has one induced source and one first-order loss. The
reported effective rates already describe growing cells. A second growth
dilution term would double-count part of the apparent loss.
"""

from functools import lru_cache
from math import exp, isfinite, sqrt

from scipy.integrate import solve_ivp, quad

S = 23.8  # reporter AU/min
GAMMA = 298.0  # AU
K = 4.71e-4  # induced PHD capacity per reporter AU, min^-2
D = 4.71e-4  # apparent loss of PHD activity, min^-1
LOW = 0.14  # effective hydroxylation relative to normoxia, 1% O2 only
END_H = 192.0


def equilibrium(oxygen_factor):
    a = S * D / (K * oxygen_factor)
    x = 0.5 * (a + sqrt(a * a + 4 * a * GAMMA))
    return x, K * x / D


X0, Y0 = equilibrium(1.0)
X1, Y1 = equilibrium(LOW)


@lru_cache(maxsize=8)
def driver(delay_h=0.0):
    """Precompute the autonomous reporter once. Optional low-pass filter.

    Elapsed hours measured from the oxygen switch, including across
    medium changes. 192 h is effectively equilibrated for the short
    delays used here. Long runs hold the last signal constant.
    """
    if not isfinite(delay_h) or delay_h < 0:
        raise ValueError("Invalid HIF response time")

    def derivative(t, z):
        x, y = z[:2]
        dx = 60.0 * (S - LOW * y * x / (x + GAMMA))
        dy = 60.0 * (K * x - D * y)
        if delay_h:
            return dx, dy, ((x - X0) / (X1 - X0) - z[2]) / delay_h
        return dx, dy

    run = solve_ivp(
        derivative,
        (0.0, END_H),
        (X0, Y0, 0.0) if delay_h else (X0, Y0),
        method="DOP853",
        rtol=2e-10,
        atol=1e-11,
        dense_output=True,
    )
    if not run.success:
        raise RuntimeError(run.message)
    return run.sol


def state(t, delay_h=0.0):
    z = driver(delay_h)(min(float(t), END_H))
    x, y = z[:2]
    scale = z[2] if delay_h else (x - X0) / (X1 - X0)
    return float(x), float(y), float(max(0.0, scale))


@lru_cache(maxsize=256)
def extent(k, delay_h=0.0):
    """Convolution of the HIF drive with mRNA loss, evaluated at 24 h."""
    value, error = quad(
        lambda t: k * exp(-k * (24.0 - t)) * state(t, delay_h)[2],
        0.0,
        24.0,
        points=(1.0, 3.0, 6.0, 9.0, 12.0),
        epsabs=1e-8,
        epsrel=1e-8,
    )
    if value <= 0 or error > 1e-6:
        raise ValueError("Unresolved transcriptional drive")
    return value
