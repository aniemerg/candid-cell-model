"""Finite medium and proliferating HeLa cells, two routes to Q34.

One well, one reference cell, no interchange of nM, µM and pmol.
The cell state is in µM-equivalents U, the extracellular stocks and
cumulative chemical events are in pmol per *well*. The same intracellular
transport and shared TGT kinetics as the SC03 projection are used. Enzyme
supply and intrinsic loss are analytically balanced here. An external
integrator may instead provide changing enzyme amounts and ATP at each
step. No second source of protein is added by the reaction equations.

Burtnyak et al. doi:10.1073/pnas.2425364122 Fig 4 and S9, Hung et al.
doi:10.1093/nar/gkac1231 Figs 2 and 4. In both LC-MS preparations the
nominal 2 mL medium is a real amount, not a clamped concentration. Initial
cell count, viable volumes and recovery in the actual wells are unknown.
"""
from dataclasses import dataclass, replace
from functools import lru_cache
import math

import numpy as np
from scipy.integrate import solve_ivp

from .context import Context
from .profile import load_profile
from .queuine import (
    K_NUCLEOSIDE_NM, K_TRANSPORT_NM, DONORS_UM, K_ACCEPTOR, K_DONOR,
    SPECIES, exchange, glycosylation, transport_q,
)

# Apparent capacities for whole preparations, NOT per cell. Fig 4A
# combines imported Q and QMP in QNG1-KO, Fig 4B measures q in QTRT1-KO.
VQ_PMOL_H = .87 * 60
Vq_PMOL_H = .13 * 60
# Individual-substrate human QNG1 measurements, Hung et al. Fig 4, 37 °C.
# 0.481 ± 0.043 µM/min at 2 µM protein, 33 µM Q-5′MP. The much smaller
# direct Q flux (0.040 ± 0.002) is left out of the primary scenario.
QMP_TURNOVER_H_AT_33 = .481 / 2 * 60
Q_TURNOVER_H_AT_33 = .040 / 2 * 60
# Borrowed mature tRNA lifetime in chicken muscle, Nwagwu and Nana 1980,
# summarized in https://pmc.ncbi.nlm.nih.gov/articles/PMC10275265/ .
# Mature tRNA loss and growth dilution have distinct fates. In particular,
# growth alone neither releases a metabolite nor loses any mark per well.
TRNA_LOSS = math.log(2) / 50
# No specific human kinase is assigned to Q. An effective pool at 0.05 µM
# represents the unknown activity. Its concentration and turnover are not
# separately identified. Its first-order coefficient below is the quantity
# to vary. This pool is a subset of the unassigned proteome.
KINASE_REF = .05

# Names and offsets also define the public state order for the joined model.
STATES = (
    "medium_q_pmol", "medium_Q_pmol", "q_uM", "Q_uM", "QMP_uM",
    "His_Q_uM", "Asn_Q_uM", "Asp_all_uM", "Tyr_all_uM",
    "Asp_protected_uM", "Tyr_protected_uM", "manQ_uM", "galQ_uM",
    "GDP_man_uM", "UDP_gal_uM", "retired_glycosides_pmol", "unrecovered_q_pmol",
    "released_guanine_pmol", "released_R5P_pmol", "ATP_to_ADP_pmol",
    "imported_q_pmol", "imported_Q_pmol", "exported_q_pmol", "exported_Q_pmol",
    "Q_from_turnover_pmol", "QMP_from_turnover_pmol", "ribose_direct_pmol",
    "spent_GDP_man_uM", "spent_UDP_gal_uM", "decoder_ready_u",
)
INDEX = {key: i for i, key in enumerate(STATES)}


@dataclass(frozen=True)
class Exposure:
    base_nm: float = 0.
    nucleoside_nm: float = 0.
    genotype: str = "WT"
    initial_cells: float = 250_000.  # scenario only, ~10^6 after two doublings
    medium_ml: float = 2.
    c: Context = Context()

    def __post_init__(self):
        if self.genotype not in ("WT", "SLC35F2_KO", "QNG1_KO", "QTRT1_KO"):
            raise ValueError("Unknown genetic context")
        if (not all(math.isfinite(x) and x >= 0 for x in
                    (self.base_nm, self.nucleoside_nm, self.initial_cells, self.medium_ml))
                or self.medium_ml == 0 or self.initial_cells == 0):
            raise ValueError("Invalid input concentrations, volume or count")

    def count(self, time_h):
        return self.initial_cells * math.exp(self.c.growth * time_h)

    def scale(self, time_h):
        """pmol per U over all cells. 1 U = cytosol_pL amol per cell."""
        return self.c.pmol_per_well(1., self.count(time_h))

    @property
    def input_pmol(self):
        return self.medium_ml * (self.base_nm + self.nucleoside_nm)


@dataclass(frozen=True)
class Salvage:
    # Multipliers transfer per-cell free-base transport and the ratio
    # of *preparation* capacities. Equal populations in the two initial
    # uptake assays are an assumption. Separate scales remain replaceable.
    capacity_scale: float = 1.
    Q_over_q: float = VQ_PMOL_H / Vq_PMOL_H
    residual_scale: float = 1.
    # Returned material remains available in the medium. The separate
    # unrecovered pool is bookkeeping for an alternative interpretation
    # only, without a postulated biological destination.
    q_export_h: float = 0.
    Q_export_h: float = 0.
    q_unrecovered_h: float = 0.
    # Apparent Q phosphorylation in the linear regime at the reference
    # effective kinase abundance and permissive ATP. 1 h^-1 is assumed.
    phosphorylation_h: float = 1.
    kinase_k_uM: float = 100.
    # Half-response borrowed from SC03 l06_qng1, with time rescaled to h.
    qng1_k_uM: float = 1.
    direct_fraction: float = 0.
    trna_loss_h: float = TRNA_LOSS
    # Unidentified split following RNA turnover. Only plain Q is salvageable
    # here. manQ / galQ degradation products are accounted outside the cycle.
    to_nucleotide: float = .5
    # Optional feedback on both directions of the shared uptake system.
    # A zero coefficient means no feedback. Units are (cytosolic µM)^-1.
    feedback_inv_uM: float = 0.

    def partition_exit(self, fraction):
        """Reassign a fraction of free-base exit to the unobserved pool.

        This sensitivity preserves total first-order clearance (h^-1) at
        any given cytosolic q. Re-entry from the well may then change the
        concentration. A bookkeeping stock cannot identify a mechanism.
        See calibration/hela/q_exit.py and Burtnyak et al. S9B/C.
        """
        if not 0. <= fraction <= 1.:
            raise ValueError("Use a fraction between zero and one")
        total = self.q_export_h + self.q_unrecovered_h
        return replace(self, q_export_h=(1.-fraction)*total, q_unrecovered_h=fraction*total)

    def __post_init__(self):
        if not all(math.isfinite(v) and v >= 0 for v in vars(self).values()):
            raise ValueError("All kinetic coefficients must be finite and nonnegative")
        if not (self.kinase_k_uM and self.qng1_k_uM and self.to_nucleotide <= 1.
                and self.direct_fraction <= 1.):
            raise ValueError("Inadmissible half-saturation constant or fraction")


@dataclass(frozen=True)
class Catalysts:
    carrier: float
    tgt: float
    qng1: float
    kinase: float
    qtman: float
    qtgal: float


@lru_cache(maxsize=1)
def reference():
    return load_profile()


def balanced(well, profile=None):
    """Stationary concentrations derived from the same per-cell supply/loss."""
    pr = profile or reference()
    c = well.c
    if c.supply_scale != 1.:
        raise ValueError("Use explicit enzyme states for altered synthesis")
    levels = Catalysts(c.amount("SLC35F2", pr.carrier_fraction), c.tgt()[2],
                       c.amount("QNG1"), KINASE_REF, c.amount("QTMAN"), c.amount("QTGAL"))
    gene = {"SLC35F2_KO": "carrier", "QNG1_KO": "qng1", "QTRT1_KO": "tgt"}.get(well.genotype)
    return replace(levels, **{gene: 0.}) if gene else levels


def initial(profile=None, fractions=(0.,)*6, donors=DONORS_UM, *, well):
    """G34-depleted-of-Q start, with optional S2/S3-compatible fractions."""
    p = (profile or reference()).pulse
    if (len(fractions) != 6 or any(not 0 <= f <= 1 for f in fractions)
            or any(fractions[i] > p.accessible[i] for i in range(4))
            or any(fractions[j+4] > fractions[j+2] for j in (0, 1))
            or len(donors) != 2 or min(donors) < 0):
        raise ValueError("Incompatible initial stocks")
    x = np.zeros(len(STATES))
    x[0:2] = well.base_nm * well.medium_ml, well.nucleoside_nm * well.medium_ml
    x[5:9] = np.array(fractions[:4]) * p.pools
    x[9:11] = [(1-p.accessible[i])*p.pools[i] for i in (2, 3)]
    x[11:13] = x[7:9] - np.asarray(fractions[4:]) * p.pools[2:]
    x[13:15] = donors
    return x


def carrier_fluxes(q_nm, Q_nm, capacity, relative_carrier, kinetics, feedback=1.):
    """Fluxes into cytosol, U/h. Shared routes compete, residual q is separate.

    At zero Q this is exactly the q decomposition in queuine.transport_q.
    The cross-inhibition factors are assumed equal to apparent uptake Km
    values. The measurements do not resolve simultaneous mixed substrates.
    """
    noncarrier = transport_q(q_nm, capacity, 0., kinetics.residual_scale)
    shared_q = transport_q(q_nm, capacity, relative_carrier, 0.)
    x = q_nm / K_TRANSPORT_NM
    y = Q_nm / K_NUCLEOSIDE_NM
    return (noncarrier + feedback * shared_q * (1 + x) / (1 + x + y),
            feedback * relative_carrier * capacity * kinetics.Q_over_q * y / (1 + x + y))


def qng1_rates(nucleoside, nucleotide, active, k):
    """Competing substrates. Preserve both separate measured rates at 33 µM.

    The affinity for free Q is unknown, assigned the same scale only in
    the direct-route sensitivity. One direct event yields ribose, not R5P.
    """
    km = k.qng1_k_uM
    # With the direct pathway off, free Q does not inhibit the main route.
    competitor = k.direct_fraction * nucleoside
    scale = active * (1 + km / 33.) / (km + nucleotide + competitor)
    return QMP_TURNOVER_H_AT_33 * scale * nucleotide, Q_TURNOVER_H_AT_33 * scale * competitor



class Chemistry:
    """Per-cell kinetics coupled to a finite reservoir, suitable for reuse."""

    def __init__(self, well, k=Salvage(), profile=None):
        self.well, self.k, self.profile = well, k, profile or reference()
        self.enzymes = balanced(well, self.profile)
        self.carrier_ref = Context().amount("SLC35F2", self.profile.carrier_fraction)
        p = self.profile.pulse
        if (p.ramp_h or p.export or tuple(p.acid_recovery) != (1., 1.)
                or tuple(p.accessible[:2]) != (1., 1.) or p.trna_loss):
            raise ValueError("Use the physical pulse profile and specify turnover only once")
        self.capacity = p.uptake_u_h * k.capacity_scale

    def rates(self, x, enzyme, growth, scale, atp_factor=1.):
        """Derivative per h. ATP factor is a relative saturation, 1 when buffered.

        Growth is ln(population)/h and scale is pmol per cellular U at
        the current time. The returned ATP_to_ADP derivative in pmol/h
        is the demand on the energy system, not an ATP source.
        """
        k, pr = self.k, self.profile
        p = pr.pulse
        h, a, d, y = p.pools
        # Stop the smooth forward rates at the physical boundary. Roundoff
        # during integration is retained in the reported stocks and balances.
        q_ext = max(0., x[0]) / self.well.medium_ml
        Q_ext = max(0., x[1]) / self.well.medium_ml
        q, Q, P = max(0., x[2]), max(0., x[3]), max(0., x[4])
        mh, ma, md, my, pd, py, man, gal = x[5:13]
        gm, ug = x[13:15]
        gh, ga, gd, gy = max(0., h-mh), max(0., a-ma), max(0., d-md-pd), max(0., y-my-py)
        feedback = 1 / (1 + k.feedback_inv_uM * (q+Q+P))
        iq, iQ = carrier_fluxes(q_ext, Q_ext, self.capacity, enzyme.carrier/self.carrier_ref,
                                 k, feedback)
        oq, oQ, leak = k.q_export_h*q, k.Q_export_h*Q, k.q_unrecovered_h*q
        phos = (atp_factor * k.phosphorylation_h * enzyme.kinase/KINASE_REF *
                Q / (1 + Q/k.kinase_k_uM))
        cleave, direct = qng1_rates(Q, P, enzyme.qng1, k)
        vh, va, vd, vy = exchange(q, (gh, ga, gd, gy), enzyme.tgt,
                                  p.kcat_h, p.weights, p.kq, p.kr, p.law)
        total = vh+va+vd+vy
        vman = glycosylation(max(0., md-man), max(0., gm), enzyme.qtman, pr.glyco_h[0],
                              K_ACCEPTOR[0], K_DONOR[0])
        vgal = glycosylation(max(0., my-gal), max(0., ug), enzyme.qtgal, pr.glyco_h[1],
                              K_ACCEPTOR[1], K_DONOR[1])
        renewal = growth + k.trna_loss_h
        recycle = k.trna_loss_h * (mh + ma + md-man + my-gal)
        toP = recycle * k.to_nucleotide
        toQ = recycle - toP
        dead = k.trna_loss_h * (man+gal)
        ad, ay = p.accessible[2:]
        # Flows for maintained unmodified pools. Modified and sugar-bearing
        # tRNAs are already included in the corresponding totals.
        dd = renewal*((1-ad)*d-pd) + p.mixing_h*((1-ad)*(d-md)-pd)
        dy = renewal*((1-ay)*y-py) + p.mixing_h*((1-ay)*(y-my)-py)
        # Finite donor inventory in a per-cell reference. Basal production
        # exactly offsets dilution, leaving the glycosylation debit explicit.
        # The historical decoder is a reporter cohort, not protein synthesis.
        ready = (.5-x[29])*(.5*(gh+ga)+.8*(mh+ma))
        return np.array((
            (oq-iq)*scale, (oQ-iQ)*scale,
            iq-oq-leak+cleave+direct-total-growth*q,
            iQ-oQ+toQ-phos-direct-growth*Q, phos+toP-cleave-growth*P,
            vh-renewal*mh, va-renewal*ma, vd-renewal*md, vy-renewal*my,
            dd, dy, vman-renewal*man, vgal-renewal*gal, -vman, -vgal,
            dead*scale, leak*scale, total*scale, cleave*scale, phos*scale,
            iq*scale, iQ*scale, oq*scale, oQ*scale, toQ*scale, toP*scale,
            direct*scale, vman, vgal, ready,
        ))

    def __call__(self, t, x):
        return self.rates(x, self.enzymes, self.well.c.growth, self.well.scale(t))


def inventory(x, scale):
    """Well-wide, one queuine moiety in each base, nucleoside or nucleotide.

    The Asp and Tyr totals already include their sugar-bearing products.
    """
    return x[0] + x[1] + sum(x[2:9])*scale + x[15] + x[16]


def observe(x, scale, profile, initial_pmol):
    """One row in measured units. Also expose sufficient amounts for balances."""
    amounts = dict(zip(STATES, x, strict=True))
    free = np.asarray(profile.pulse.pools) - x[5:9]
    free[2:] -= x[9:11]
    bound = sum(x[5:9])
    for i, species in enumerate(SPECIES):
        amounts["fraction_"+species] = x[5+i]/profile.pulse.pools[i]
        amounts["accessible_"+species+"_uM"] = free[i]
    amounts.update(
        fraction_Asp_Q=(x[7]-x[11])/profile.pulse.pools[2],
        fraction_Tyr_Q=(x[8]-x[12])/profile.pulse.pools[3],
        cytosol_q_pmol=x[2]*scale, cytosol_Q_pmol=x[3]*scale, cytosol_Q5MP_pmol=x[4]*scale,
        bound_pmol=bound*scale, well_error_pmol=inventory(x, scale)-initial_pmol,
        min_physical=min(min(x), min(free), x[7]-x[11], x[8]-x[12], .5-x[29]))
    return amounts


def solve(well, hours=(24., 48.), kinetics=Salvage(), *, profile=None, start=None,
          rtol=1e-7, method="LSODA"):
    """Evaluate the physical model. No instrument recovery factor is applied."""
    f = Chemistry(well, kinetics, profile)
    x0 = initial(f.profile, well=well) if start is None else np.asarray(start)
    hours = np.asarray(hours, dtype=float)
    if (hours.ndim != 1 or not len(hours) or hours[-1] <= 0 or hours[0] < 0
            or np.any(np.diff(hours) <= 0) or x0.shape != (len(STATES),)):
        raise ValueError("Use a strictly increasing time grid and a defined well")
    start_amount = inventory(x0, well.scale(0.))
    sol = solve_ivp(f, (0., hours[-1]), x0, t_eval=hours, method=method,
                    rtol=rtol, atol=rtol*1e-3)
    if not sol.success:
        raise RuntimeError(sol.message)
    return [dict(time_h=t, cells=well.count(t),
                 **observe(x, well.scale(t), f.profile, start_amount))
            for t,x in zip(sol.t, sol.y.T, strict=True)]
