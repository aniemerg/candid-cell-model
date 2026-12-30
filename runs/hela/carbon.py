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


@dataclass(frozen=True)
class TwoStateParameters:
    """Fig. 3A fit with fixed activation exponent 4. Flux units match CarbonFlux.

    Midpoints are effective whole-pathway values in mM. The fixed exponent
    and history labels describe an assumed response shape. They do not
    identify a molecular cooperativity or a transition rate. Mulukutla et al.
    2014, https://doi.org/10.1371/journal.pone.0098756 Fig. 3A supplies
    0–6 h net uptake slopes. The independent lactate fraction comes from
    Del Dotto et al. 2025, https://doi.org/10.1186/s10020-025-01378-0
    Fig. 1, approximate 24 h paired exchange. Reference active amounts
    and spare LDHA capacity are assumptions shared with CarbonParameters.
    See calibration/hela/carbon_revision.py for postselection development.
    """
    vmax: float = 350.2187382290532
    basal_half: float = 0.48099709925582634
    basal_fraction: float = 0.3881538101129194
    activation_hg: float = 1.1995654686362704
    activation_lg: float = 16.465016342406297
    lactate_fraction: float = 10.1 / (2 * 5.4)
    glut1_reference: float = 100_000.0
    ldha_reference: float = 1_000_000.0
    lactate_capacity: float = 2 * 350.2187382290532 * 1.25


@dataclass(frozen=True)
class TwoStateCarbonFlux:
    """Rates in nmol per million cells per hour.

    Other carbon is supplied as pyruvate equivalents. An absent input is
    unmeasured and is left unmodeled. Reduction consumes one pyruvate and
    one NADH per lactate. Only the glucose-derived part has assigned ATP.
    """
    glucose_uptake: float
    glucose_lactate: float
    other_carbon_lactate: float
    lactate_release: float
    unassigned_glucose: float
    unassigned_other_pyruvate: float | None
    glucose_lactate_linked_atp: float
    ldha_nadh_consumption: float


def two_state_flux(glucose_mM: float, history: str, surface_glut1_copies: float,
                   active_ldha_tetramers: float,
                   other_pyruvate_supply: float | None = None,
                   parameters: TwoStateParameters = TwoStateParameters()) -> TwoStateCarbonFlux:
    """Effective two-state glucose entry and LDHA-limited lactate formation.

    A basal and activated fraction share a saturating transport envelope.
    The activated fraction uses a fixed fourth-power response. History is
    an input describing preconditioning, with no inferred transition rate.
    If supplied, other pyruvate equivalents compete proportionally with
    glucose-derived pyruvate for the assumed LDHA capacity. The caller
    owns substrate, NADH and product stocks and their allocation.
    """
    p = parameters
    values = (glucose_mM, surface_glut1_copies, active_ldha_tetramers,
              p.vmax, p.basal_half, p.basal_fraction, p.activation_hg,
              p.activation_lg, p.lactate_fraction, p.glut1_reference, p.ldha_reference,
              p.lactate_capacity)
    if not all(isfinite(v) and v >= 0 for v in values):
        raise ValueError("Amounts and parameters must be finite and nonnegative")
    if min(p.basal_half, p.activation_hg, p.activation_lg,
           p.glut1_reference, p.ldha_reference) <= 0:
        raise ValueError("Midpoints and reference amounts must be positive")
    if p.basal_fraction > 1 or p.lactate_fraction > 1 or history not in ("HG", "LG"):
        raise ValueError("Use HG or LG and fractions in [0, 1]")
    if other_pyruvate_supply is not None and (
            not isfinite(other_pyruvate_supply) or other_pyruvate_supply < 0):
        raise ValueError("Other pyruvate supply must be finite and nonnegative")
    midpoint = p.activation_hg if history == "HG" else p.activation_lg
    if glucose_mM >= midpoint:
        activation = 1 / (1 + (midpoint / glucose_mM) ** 4)
    else:
        ratio = (glucose_mM / midpoint) ** 4
        activation = ratio / (1 + ratio)
    envelope = glucose_mM / (p.basal_half + glucose_mM)
    uptake = (p.vmax * (surface_glut1_copies / p.glut1_reference) * envelope
              * (p.basal_fraction + (1 - p.basal_fraction) * activation))
    # This transferred carbon fraction is independent of the 3B release.
    glucose_request = 2 * uptake * p.lactate_fraction
    other_request = other_pyruvate_supply if other_pyruvate_supply is not None else 0.0
    requested = glucose_request + other_request
    capacity = p.lactate_capacity * active_ldha_tetramers / p.ldha_reference
    share = min(1.0, capacity / requested) if requested else 1.0
    glucose_lactate = glucose_request * share
    other_lactate = other_request * share
    lactate = glucose_lactate + other_lactate
    return TwoStateCarbonFlux(
        uptake, glucose_lactate, other_lactate, lactate,
        max(0.0, uptake - glucose_lactate / 2),
        None if other_pyruvate_supply is None else max(0.0, other_request - other_lactate),
        glucose_lactate, lactate,
    )
