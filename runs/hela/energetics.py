"""Reduced HeLa energetics for a glucose switch.

Amounts are fmol/cell and time is seconds. ATP and ADP denote exchangeable
adenylate equivalents. Matrix and non-matrix pools exchange ATP for ADP.
The non-matrix compartment lumps cytosol, nucleus and unresolved space.
All kinetic constants without direct measurements are replaceable scenario
assumptions. See calibration/hela/data/adenylates/energetics.md.

This module owns the reactions it returns. A caller coupling it to the cell
must apply each ATP cost once. In particular, translation includes both
charging (ATP -> AMP) and two ATP -> ADP equivalents for GTP recycling.
"""
from dataclasses import dataclass, fields
from math import isfinite

from .carbon import TwoStateParameters, two_state_flux

AVOGADRO = 6.02214076e23
MOLECULES_PER_FMOL = AVOGADRO * 1e-15
DEFAULT_RESIDUES_S = 16_998_412.0


def _positive_fraction(value, half):
    return value / (half + value) if value > 0 else 0.0


def _bounded_activity(value, half, reference):
    """Saturating activity, normalized at the reference and capped at one."""
    return min(1.0, _positive_fraction(value, half) / _positive_fraction(reference, half))


@dataclass(frozen=True)
class EnergyParameters:
    """Scenario constants. Amounts fmol/cell, volumes pL, concentrations mM."""
    cell_pl: float = 2.425
    matrix_volume_fraction: float = .10
    atp_fmol: float = 2.33
    adp_fmol: float = 1.19
    amp_fmol: float = .17
    matrix_cyt_atp_ratio: float = 1.9 / 4.6
    matrix_atp_adp_ratio: float = 1.0
    glucose_reference_mM: float = 10.0
    cyt_glucose_reference_mM: float = 1.0
    glucose_efflux_tau_s: float = 20.0
    hk_glucose_half_mM: float = .1
    atp_half_mM: float = .1
    adp_half_mM: float = .1
    glycolytic_tau_s: float = 5.0
    pyruvate_reference_mM: float = .1
    oxygen_reference_mM: float = .2
    oxygen_half_mM: float = .001
    matrix_adp_half_mM: float = .05
    oxygen_fmol_s: float = .02525
    atp_per_oxygen: float = 4.7
    reserve_seconds: float = 300.0
    reserve_capacity_multiple: float = 2.0
    matrix_demand_fraction: float = .10
    ant_atp_half_mM: float = .2
    ant_adp_half_mM: float = .02
    ant_forward_equilibrium: float = 100.0
    ak_half_mM: float = .1
    ak_equilibrium: float = .28
    residues_s: float = DEFAULT_RESIDUES_S

    def __post_init__(self):
        for field in fields(self):
            x = getattr(self, field.name)
            if not isfinite(x) or x <= 0:
                raise ValueError(f"{field.name} must be finite and positive")
        if self.matrix_volume_fraction >= 1 or self.matrix_demand_fraction >= 1:
            raise ValueError("Volume and demand fractions must be below one")


@dataclass(frozen=True)
class EnergyState:
    """All stocks in fmol/cell. Reserve is fmol O2-equivalent/cell."""
    cyt_atp: float
    cyt_adp: float
    cyt_amp: float
    matrix_atp: float
    matrix_adp: float
    matrix_amp: float
    free_glucose: float
    phosphorylated_glucose: float
    pyruvate: float
    reserve_oxygen_equivalent: float

    def vector(self):
        return tuple(getattr(self, f.name) for f in fields(self))

    @classmethod
    def from_vector(cls, values):
        return cls(*values)


@dataclass(frozen=True)
class EnergyModel:
    """Reference state and effective rates determined from the scenario."""
    parameters: EnergyParameters
    carbon: TwoStateParameters
    initial: EnergyState
    history: str
    glucose_flux_ref: float
    lactate_rate_per_pyruvate: float
    oxidation_rate_per_pyruvate: float
    biosynthesis_rate_per_pyruvate: float
    ant_vmax: float
    ak_vmax: float
    other_cyt_demand_ref: float
    matrix_demand_ref: float


@dataclass(frozen=True)
class EnergyFluxes:
    """Rates fmol/cell/s, except residues_s which is residues/cell/s."""
    glucose_in: float
    glucose_out: float
    glucose_phosphorylation: float
    glycolysis: float
    lactate: float
    pyruvate_biosynthesis: float
    oxygen_from_glucose: float
    oxygen_from_reserve: float
    mitochondrial_atp: float
    ant_export: float
    adenylate_kinase_forward: float
    translation_atp_to_amp: float
    translation_atp_to_adp: float
    residues_s: float
    other_cyt_atp_to_adp: float
    matrix_atp_to_adp: float
    oxygen_from_glutamine: float = 0.0

    @property
    def oxygen(self):
        return self.oxygen_from_glucose + self.oxygen_from_reserve + self.oxygen_from_glutamine

    @property
    def glycolytic_atp_net(self):
        return 4 * self.glycolysis - 2 * self.glucose_phosphorylation


def _volumes(p):
    m = p.cell_pl * p.matrix_volume_fraction
    return p.cell_pl - m, m


def _ant_drive(tc, dc, tm, dm, p):
    return ((tm * dc - tc * dm / p.ant_forward_equilibrium)
            / ((p.ant_atp_half_mM + tm + tc) * (p.ant_adp_half_mM + dc + dm)))


def _ak_drive(t, d, a, p):
    reverse = t * a / p.ak_equilibrium
    return ((d * d - reverse) / (p.ak_half_mM ** 2 + d * d + reverse))


def make_energy_model(parameters=EnergyParameters(), carbon=TwoStateParameters(),
                      history="HG"):
    """Initialize at the fed reference. Raises for incompatible assumptions.

    The reference is constrained by Zhao whole-cell adenylates, Arai's
    compartment ATP ratio, Herst mitochondrial OCR, and the shared carbon
    law. Other demand and effective exchange activities close the reference
    balances. They are inferred, not independently measured.
    """
    p = parameters
    vc, vm = _volumes(p)
    matrix_fraction = (vm * p.matrix_cyt_atp_ratio / (vc + vm * p.matrix_cyt_atp_ratio))
    tm = p.atp_fmol * matrix_fraction
    dm = tm / p.matrix_atp_adp_ratio
    tc, dc, ac = p.atp_fmol - tm, p.adp_fmol - dm, p.amp_fmol
    if min(tc, dc, ac, tm, dm) <= 0:
        raise ValueError("Incompatible compartment allocation")
    c = two_state_flux(p.glucose_reference_mM, history, carbon.glut1_reference,
                       carbon.ldha_reference, parameters=carbon)
    # nmol/(million cells h) equals fmol/(cell h).
    q = c.glucose_uptake / 3600
    lac = c.glucose_lactate / 3600
    pyr = p.pyruvate_reference_mM * p.cell_pl
    residual = 2 * q - lac - p.oxygen_fmol_s / 3
    if q <= 0 or residual < 0:
        raise ValueError("Reference glucose carbon cannot supply the stated OCR and lactate")
    oxygen_atp = p.atp_per_oxygen * p.oxygen_fmol_s
    matrix_demand = oxygen_atp * p.matrix_demand_fraction
    ant_ref = oxygen_atp - matrix_demand
    cyt_demand = 2 * q + ant_ref - 4 * p.residues_s / MOLECULES_PER_FMOL
    ant_drive = _ant_drive(tc / vc, dc / vc, tm / vm, dm / vm, p)
    ak_drive = _ak_drive(tc / vc, dc / vc, ac / vc, p)
    if cyt_demand < 0 or ant_drive <= 0 or ak_drive >= 0:
        raise ValueError("Reference cannot sustain demand or reversible exchange")
    initial = EnergyState(tc, dc, ac, tm, dm, 0.,
                          p.cyt_glucose_reference_mM * vc, q * p.glycolytic_tau_s,
                          pyr, p.oxygen_fmol_s * p.reserve_seconds)
    return EnergyModel(p, carbon, initial, history, q, lac / pyr,
                       2 * p.oxygen_fmol_s / (3 * pyr), residual / pyr,
                       ant_ref / ant_drive, (p.residues_s / MOLECULES_PER_FMOL) / -ak_drive,
                       cyt_demand, matrix_demand)


def oxygen_capacity(state, model, oxygen_mM):
    """ADP- and oxygen-dependent acceptor capacity before fuel limitation."""
    p=model.parameters
    _,vm=_volumes(p)
    return (p.oxygen_fmol_s
            * _positive_fraction(max(0.,state.matrix_adp)/vm,p.matrix_adp_half_mM)
            / _positive_fraction(model.initial.matrix_adp/vm,p.matrix_adp_half_mM)
            * _positive_fraction(oxygen_mM,p.oxygen_half_mM)
            / _positive_fraction(p.oxygen_reference_mM,p.oxygen_half_mM))


def energy_fluxes(state, model, glucose_mM, surface_glut1_copies,
                  active_ldha_tetramers, oxygen_mM=None, residues_s=None):
    """Evaluate rates using current stocks and externally supplied active chains.

    Oxygen is a clamped external concentration. Optional residues_s is
    requested translation, with ATP availability limiting realized synthesis.
    The glucose-switch transport approximation is local to the reference.
    """
    p, c = model.parameters, model.carbon
    if oxygen_mM is None:
        oxygen_mM = p.oxygen_reference_mM
    if residues_s is None:
        residues_s = p.residues_s
    if not all(isfinite(v) and v >= 0 for v in (glucose_mM, oxygen_mM, residues_s)):
        raise ValueError("External concentrations and demand must be finite and nonnegative")
    if not all(isfinite(v) for v in state.vector()):
        raise ValueError("State must be finite")
    # Tolerate tiny negative numerical overshoots in rate evaluation.
    tc, dc, ac, tm, dm, am, g, i, pyr, fuel = (max(0., v) for v in state.vector())
    vc, vm = _volumes(p)
    tc_m, dc_m, ac_m, tm_m, dm_m = tc / vc, dc / vc, ac / vc, tm / vm, dm / vm
    t_ref = model.initial.cyt_atp / vc
    d_ref = model.initial.cyt_adp / vc
    tm_ref = model.initial.matrix_atp / vm
    cf = two_state_flux(glucose_mM, model.history, surface_glut1_copies,
                        active_ldha_tetramers, parameters=c)
    # The carbon law is a net uptake law at the reference. Its gross influx
    # is increased by the reference efflux. Both directions scale with GLUT1.
    glut_scale = surface_glut1_copies / c.glut1_reference
    g_ref = model.initial.free_glucose
    efflux_ref = g_ref / p.glucose_efflux_tau_s
    glucose_in = cf.glucose_uptake / 3600 * (1 + efflux_ref / model.glucose_flux_ref)
    glucose_out = glut_scale * g / p.glucose_efflux_tau_s
    hk = (model.glucose_flux_ref
          * min(1., _positive_fraction(g / vc, p.hk_glucose_half_mM)
                / _positive_fraction(p.cyt_glucose_reference_mM, p.hk_glucose_half_mM))
          * _bounded_activity(tc_m, p.atp_half_mM, t_ref))
    glycolysis = i / p.glycolytic_tau_s * _bounded_activity(dc_m, p.adp_half_mM, d_ref)
    ldha_scale = active_ldha_tetramers / c.ldha_reference
    lactate = min(model.lactate_rate_per_pyruvate * pyr * ldha_scale,
                  c.lactate_capacity * ldha_scale / 3600)
    bio = model.biosynthesis_rate_per_pyruvate * pyr
    oxygen_wanted = oxygen_capacity(state, model, oxygen_mM)
    o_glc = min(oxygen_wanted, 3 * model.oxidation_rate_per_pyruvate * pyr)
    fuel_ref = model.initial.reserve_oxygen_equivalent
    fuel_activity = _positive_fraction(fuel, .1 * fuel_ref)
    o_res = min(max(0., oxygen_wanted - o_glc),
                p.oxygen_fmol_s * p.reserve_capacity_multiple * fuel_activity)
    ant = model.ant_vmax * _ant_drive(tc_m, dc_m, tm_m, dm_m, p)
    ak = model.ak_vmax * _ak_drive(tc_m, dc_m, ac_m, p)
    t_activity = _bounded_activity(tc_m, p.atp_half_mM, t_ref)
    residues = residues_s * t_activity
    matrix_demand = model.matrix_demand_ref * _bounded_activity(tm_m, p.atp_half_mM, tm_ref)
    return EnergyFluxes(glucose_in, glucose_out, hk, glycolysis, lactate, bio,
                        o_glc, o_res, p.atp_per_oxygen * (o_glc + o_res), ant, ak,
                        residues / MOLECULES_PER_FMOL,
                        2 * residues / MOLECULES_PER_FMOL, residues,
                        model.other_cyt_demand_ref * t_activity, matrix_demand)


def energy_derivative(state, flux):
    """Stock changes fmol/cell/s in EnergyState.vector order.

    ATP -> AMP charging costs two high-energy bonds. AK redistributes
    adenylates without creating them. One O2 per 1/3 pyruvate is a lumped
    glucose oxidation balance including the glycolytic reducing equivalent.
    """
    f = flux
    cyt_prod = f.glycolytic_atp_net + f.ant_export
    hydrolysis = f.other_cyt_atp_to_adp + f.translation_atp_to_adp
    cyt_atp = cyt_prod - hydrolysis - f.translation_atp_to_amp + f.adenylate_kinase_forward
    cyt_adp = -cyt_prod + hydrolysis - 2 * f.adenylate_kinase_forward
    cyt_amp = f.translation_atp_to_amp + f.adenylate_kinase_forward
    matrix_atp = f.mitochondrial_atp - f.ant_export - f.matrix_atp_to_adp
    matrix_adp = -matrix_atp
    return (cyt_atp, cyt_adp, cyt_amp, matrix_atp, matrix_adp, 0.,
            f.glucose_in - f.glucose_out - f.glucose_phosphorylation,
            f.glucose_phosphorylation - f.glycolysis,
            2 * f.glycolysis - f.lactate - f.oxygen_from_glucose / 3
            - f.pyruvate_biosynthesis, -f.oxygen_from_reserve)


def atp_sensor_ratio(atp_mM, kd_mM=.66, hill=2.1, dynamic_range=2.3):
    """AT1.03 ratio relative to ATP-free ratio, assuming in-vitro response.

    Kd is temperature dependent. The measured instrument-specific zero and
    maximum are unknown. Normalize this function to the initial value for
    comparison with R/R0. Input approximates sensor-accessible MgATP.
    """
    if (not all(isfinite(x) for x in (atp_mM, kd_mM, hill, dynamic_range))
            or atp_mM < 0 or kd_mM <= 0 or hill <= 0 or dynamic_range < 1):
        raise ValueError("Invalid sensor parameters")
    if atp_mM >= kd_mM:
        occupied = 1 / (1 + (kd_mM / atp_mM) ** hill)
    else:
        x = (atp_mM / kd_mM) ** hill
        occupied = x / (1 + x)
    return 1 + (dynamic_range - 1) * occupied


def glucose_sensor_ratio(glucose_mM, kd_mM=.7, dynamic_range=1.5):
    """FLII12Pglu-700µδ6 approximate ratio relative to glucose-free ratio."""
    if (not all(isfinite(x) for x in (glucose_mM, kd_mM, dynamic_range))
            or glucose_mM < 0 or kd_mM <= 0 or dynamic_range < 1):
        raise ValueError("Invalid sensor parameters")
    return 1 + (dynamic_range - 1) * _positive_fraction(glucose_mM, kd_mM)


def sensor_readouts(state, model, atp_kd_mM=.66, atp_range=2.3, glucose_range=1.5):
    """Normalized optical ratios R(t)/R(0) for matrix ATP and cyt glucose."""
    vc, vm = _volumes(model.parameters)
    start = model.initial
    atp = atp_sensor_ratio(max(0., state.matrix_atp) / vm, atp_kd_mM, dynamic_range=atp_range)
    atp0 = atp_sensor_ratio(start.matrix_atp / vm, atp_kd_mM, dynamic_range=atp_range)
    glu = glucose_sensor_ratio(max(0., state.free_glucose) / vc, dynamic_range=glucose_range)
    glu0 = glucose_sensor_ratio(start.free_glucose / vc, dynamic_range=glucose_range)
    return atp / atp0, glu / glu0


@dataclass(frozen=True)
class ChannelEnergyModel:
    """Post-release rival with local mitochondrial ATP supply to bound HK.

    The base model retains the same pools. The fraction is the share of
    glucose phosphorylation receiving one ATP through a locally recycled
    mitochondrial ATP/ADP exchange. It is an assumed fraction.
    """
    base: EnergyModel
    matrix_hk_fraction: float


@dataclass(frozen=True)
class ChannelEnergyFluxes:
    base: EnergyFluxes
    matrix_hk_atp: float


def make_channel_energy_model(parameters=EnergyParameters(), carbon=TwoStateParameters(),
                              history="HG", matrix_hk_fraction=.25):
    """Reallocate reference ATP export to local HK without changing total demand.

    The local path consumes matrix ATP and returns ADP. Its effective exchange
    is separate from the remaining bulk ANT flux. This is a coarse model of
    OMM-associated hexokinase and VDAC coupling, not a measured channel rate.
    """
    from dataclasses import replace
    if not isfinite(matrix_hk_fraction) or not 0 <= matrix_hk_fraction <= 1:
        raise ValueError("The local HK fraction must lie between zero and one")
    base = make_energy_model(parameters, carbon, history)
    ref = energy_fluxes(base.initial, base, parameters.glucose_reference_mM,
                        carbon.glut1_reference, carbon.ldha_reference)
    local = matrix_hk_fraction * ref.glucose_phosphorylation
    if local >= ref.ant_export:
        raise ValueError("Local HK demand exceeds reference mitochondrial ATP export")
    base = replace(base, ant_vmax=base.ant_vmax * (ref.ant_export - local) / ref.ant_export)
    return ChannelEnergyModel(base, matrix_hk_fraction)


def channel_energy_fluxes(state, model, glucose_mM, surface_glut1_copies,
                          active_ldha_tetramers, oxygen_mM=None, residues_s=None):
    """Evaluate the optional local HK route in fmol/cell/s."""
    base = model.base
    f = energy_fluxes(state, base, glucose_mM, surface_glut1_copies,
                      active_ldha_tetramers, oxygen_mM, residues_s)
    _, vm = _volumes(base.parameters)
    tm = max(0., state.matrix_atp) / vm
    tm_ref = base.initial.matrix_atp / vm
    activity = _bounded_activity(tm, base.parameters.atp_half_mM, tm_ref)
    return ChannelEnergyFluxes(f, model.matrix_hk_fraction * f.glucose_phosphorylation * activity)


def channel_energy_derivative(state, flux):
    """Move local HK ATP use from cytosol to matrix, preserving adenylates."""
    d = list(energy_derivative(state, flux.base))
    h = flux.matrix_hk_atp
    d[0] += h
    d[1] -= h
    d[3] -= h
    d[4] += h
    return tuple(d)
