"""Effective net glucose entry and lactate release for a fed HeLa cell.

Units of flux are nmol per million cells per hour. This is a coarse-grained
law for the Mulukutla et al. (2014) 0–6 h exchange measurements, not an
elementary GLUT1 or LDHA rate law. The history label represents the observed
preconditioned state. It is not a prediction of how that state evolves.
"""
from dataclasses import dataclass
from math import isfinite

# 1 nmol / 10^6 cells / hour, in molecules / cell / second.
MOLECULES_PER_CELL_SECOND_PER_FLUX = 6.02214076e23 * 1e-15 / 3600


@dataclass(frozen=True)
class CarbonParameters:
    """Reference-state effective quantities from the grouped calibration.

    V and capacity are nmol/(million cells hour), K values are mM.
    The primary fit uses a shared Michaelis midpoint. The spare LDHA
    capacity and active-copy reference amounts are assumptions. See
    calibration/hela/outputs/carbon/README.md for sources and limitations.
    """
    vmax: float = 338.8750609326197
    k_hg: float = 1.8596835235999474
    k_lg: float = 1.8596835235999474
    hill: float = 1.0
    lactate_fraction: float = 10.1 / (2 * 5.4)
    glut1_reference: float = 100_000.0
    ldha_reference: float = 1_000_000.0
    lactate_capacity: float = 847.1876523315493


@dataclass(frozen=True)
class CarbonFlux:
    glucose_uptake: float
    lactate_release: float
    unassigned_glucose: float
    lactate_linked_atp: float


def carbon_flux(glucose_mM: float, history: str, surface_glut1_copies: float,
                active_ldha_tetramers: float,
                parameters: CarbonParameters = CarbonParameters()) -> CarbonFlux:
    """Net uptake and lactate secretion, with nonnegative carbon balance.

    Carrier and enzyme inputs are active copies or tetramers per cell. The
    reference amounts and spare LDHA capacity are assumed, replaceable scales.
    Lactate-linked ATP is one net ATP per lactate formed from glucose. The
    remaining glucose carbon may enter other fates and its ATP is unknown.
    """
    p = parameters
    values = (glucose_mM, surface_glut1_copies, active_ldha_tetramers,
              p.vmax, p.k_hg, p.k_lg, p.hill, p.lactate_fraction,
              p.glut1_reference, p.ldha_reference, p.lactate_capacity)
    if not all(isfinite(v) and v >= 0 for v in values):
        raise ValueError("Amounts and parameters must be finite and nonnegative")
    if min(p.k_hg, p.k_lg, p.hill, p.glut1_reference, p.ldha_reference) <= 0:
        raise ValueError("Half-saturation, exponent and reference amounts must be positive")
    if p.lactate_fraction > 1 or history not in ("HG", "LG"):
        raise ValueError("Use HG or LG and a carbon fraction in [0, 1]")
    k = p.k_hg if history == "HG" else p.k_lg
    # Equivalent to G^n/(K^n+G^n), with the ratio kept bounded.
    if glucose_mM == 0:
        occupancy = 0.0
    elif glucose_mM >= k:
        occupancy = 1 / (1 + (k / glucose_mM) ** p.hill)
    else:
        ratio = (glucose_mM / k) ** p.hill
        occupancy = ratio / (1 + ratio)
    uptake = p.vmax * (surface_glut1_copies / p.glut1_reference) * occupancy
    capacity = p.lactate_capacity * (active_ldha_tetramers / p.ldha_reference)
    lactate = min(2 * uptake * p.lactate_fraction, capacity)
    return CarbonFlux(uptake, lactate, max(0.0, uptake - lactate / 2), lactate)
