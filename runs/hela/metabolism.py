"""Coupled HeLa glycolysis, glycogen, monocarboxylate exchange and free NAD(H).

Time here is seconds, amounts fmol/cell. All returned rates are applied
once in cell.py. Split the two priming ATPs across HK and PFK. A G6P
equivalent from glycogen bypasses HK. Store one glucosyl residue with
one ATP-equivalent UTP regeneration cost. Pi, protons, upstream sugar
activation and the mitochondrial redox chain are effective boundaries.
The exchangeable pyridine pool excludes unmeasured protein-bound NAD.
"""

from dataclasses import dataclass, replace
from math import isfinite
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from . import fuel

import numpy as np
from scipy.optimize import brentq

from . import energetics as en
from . import lower
from .expression import GENES as ORIGINAL, OTHER, RIBOSOME, BASE_GROWTH
from .redox import apparent_equilibrium

# Cytosolic translated chains. Matrix and membrane proteins are assumed
# delivered rapidly. Subtract their full copy, residue and loss budgets
# from the bulk group before assigning a template and active fraction.
EXTRA = tuple(
    dict(
        LDHB="P07195",
        GAPDH="P04406",
        PGK1="P00558",
        SLC16A1="P53985",
        SLC16A3="O15427",
        BSG="P35613",
        MDH1="P40925",
        MDH2="P40926",
        GOT1="P17174",
        GOT2="P00505",
        SLC25A11="Q02978",
        SLC25A13="Q9UJS0",
        SLC25A12="O75746",
        PYGL="P06737",
        GYS1="P13807",
        GYG1="P46976",
    ).items()
)
GENES = ORIGINAL + tuple(g for g, _ in EXTRA)
NAMES = (*GENES, RIBOSOME, *OTHER)
I = {g: j for j, g in enumerate(NAMES)}
N = len(NAMES)
# Full cytosolic 6 aa/s program would require 53.9% of MDH1 mRNAs
# even at maximum packing. Assign 60% to this gene as an explicit
# feasibility assumption. Other transcripts retain their global setting.
MDH1_MIN = 0.60
# An optional second cohort keeps all earlier predictions reproducible.
# These are translated and removed from the corresponding bulk groups.
EXTENDED = EXTRA + tuple(
    dict(
        SLC38A1="Q9H2H9",
        SLC38A2="Q96QD8",
        SLC1A5="Q15758",
        GLS="O94925",
        GLUD1="P00367",
        SLC25A5="P05141",
        ATP5F1A="P25705",
        AK1="P00568",
    ).items()
)


def active_overrides(cfg, extended=False):
    """At 6 aa/s GLUD1 needs >50.24% template access for this abundance."""
    overrides = (("MDH1", max(cfg.active_fraction, MDH1_MIN)),)
    if extended:
        overrides += (("GLUD1", max(cfg.active_fraction, 0.55)),)
    return overrides


# Units and sources. See calibration/hela/data/redox and data/glycogen.
# Recombinant human homotetramers, PMID 35646544, Table 1. Pyruvate
# titration kcat per putative catalytic site, s^-1. Apparent Km values
# for pyruvate and NADH from their separate titrations, µM, pH 7.4.
LDHA = (153.46, 53.91, 16.38)
LDHB = (188.45, 42.83, 48.39)
# PMID 19430704, purified human erythrocyte GAPDH, apparent NAD+ Km in µM.
GAPDH_NAD_K = 17.8
# Approximate lactate and pyruvate uptake Km, mM. MCT4, MDA-MB-231
# sensor study PMID 31719150. MCT1 from the compilation in PMC7321766.
# Symmetric apparent binding and common turnover are simplifying assumptions.
MCT1 = (3.5, 0.7)
MCT4 = (1.7, 4.2)
RESIDUE_PG = 0.16214  # 162.14 g/mol per anhydroglucose residue
# HeLa lactate in no added glucose, 7 ± 9 nmol/min/mg (6 preparations),
# doi:10.1111/j.1742-4658.2006.05214.x Table 2. Convert 250 pg/cell,
# divide by two lactate per glucosyl unit. Treat as an *upper attribution*
# of observed lactate to glycogen, with substantial uncertainty.
MOBILIZATION = 7.0 * 0.25 / 60.0 / 2.0
STATE = (
    "glucose_6p_fmol",
    "glycogen_fmol",
    "lactate_fmol",
    "nadh_fmol",
    "pyruvate_out_pmol",
    "oxidized_pyruvate_pmol",
    "formed_nadh_fmol",
    "ldh_net_fmol",
    "shuttled_nadh_fmol",
    "diluted_nadh_fmol",
    "glycogen_deposited_fmol",
    "glycogen_released_fmol",
    "glycogen_diluted_fmol",
)
J = {g: j for j, g in enumerate(STATE)}


@dataclass(frozen=True)
class Parameters:
    # Reference concentrations. Cytosolic free NAD+ from Sallin et al.
    # doi:10.7554/eLife.32638. Whole-cell lactate and pyruvate, Choe
    # et al. doi:10.1016/j.bpj.2025.03.037 Data S1, glucose-rich HeLa.
    nad_uM: float = 49.8
    lactate_mM: float = 4.927351
    ph_in: float = 7.2
    ph_out: float = 7.4
    # Leippe et al., PMC11292620 Fig 3A, 25 mM glucose. The 10 mM
    # reference borrows the replete store, not measured in this culture.
    fed_glycogen_pg: float = 19.0
    initial_glycogen_pg: float = 19.0
    mobilization_fmol_s: float = MOBILIZATION
    synthesis_h: float = 0.12  # replaceable relaxation toward the fed amount
    # Zero glycogen can be requested without changing the carbon law.
    # Choe et al., same Data S1, G6P+F6P and FBP whole-cell equivalents.
    # Contrast Xie et al. doi:10.1074/jbc.M115.704825, Table 2,
    # 6 mM glucose for 2 h, 0.18+0.16 mM and 0.46 mM respectively.
    g6p_mM: float = 0.0815 + 0.0716
    fbp_mM: float = 1.141
    # h^-1 for correction of over-accumulation is not specified. Instead
    # use smooth inhibitory feedback with unit basal multiplier.
    hk_product_ratio: float = 2.0
    # One = original FBP feedback. Zero removes this assumed response.
    pfk_product_feedback: float = 1.0
    # 0 original, 1 uses the effective PFK-P shape described below.
    pfkp_response: float = 0.0
    lower_saturation: float = 3.0
    # Relative pyruvate mobility is uncertain. Borrow binding constants
    # only. Assign 0.35 of the lactate turnover per occupied carrier.
    pyruvate_mobility: float = 0.35
    surface_fraction: float = 0.5
    shuttle_capacity: float = 2.0  # multiple of the required reference net flux
    ldh_site_fraction: float = 1.0
    # Proportional to measured chain counts, not overexpressed lysate.
    redox_buffer: float = 1.0  # free pool only, or an instantaneous buffer

    def __post_init__(self):
        if not all(isfinite(v) and v >= 0.0 for v in vars(self).values()):
            raise ValueError("Require finite nonnegative metabolic parameters")
        if (
            not all(
                (
                    self.g6p_mM,
                    self.fbp_mM,
                    self.nad_uM,
                    self.lactate_mM,
                    self.surface_fraction,
                    self.ldh_site_fraction,
                    self.hk_product_ratio,
                    self.redox_buffer,
                )
            )
            or max(self.surface_fraction, self.ldh_site_fraction, self.pfkp_response) > 1.0
            or min(self.shuttle_capacity, self.lower_saturation) <= 1.0
        ):
            raise ValueError("Check fractions, saturations and required concentrations")


def effector(adp, amp):
    """Relative PFK-P activation by adenylates, concentrations in mM.

    Recombinant human enzyme, TEA pH 7.4, 10 mM MgCl2, 25 C incubation.
    DOI 10.1042/BCJ20200656 Table 3. F6P specificity increased by 129%
    with 0.6 mM ADP and 162% with 1.2 mM AMP in separate assays.
    Use a common saturating form through those two single-agent ratios.
    The common site and high-dose plateaus are hypotheses.
    """
    d, a = adp / 0.6, amp / 1.2
    return 1.0 + (2 * 1.29 * d + 2 * 1.62 * a) / (1.0 + d + a)


def pfkp(v, atp, adp, amp, reference, vc):
    """Shape from recombinant PFK-P, amplitude from the fed carbon budget.

    Table 2, same source. ATP and F6P K0.5 in mM, Hill coefficients
    from separate titrations. Apply the measured cooperativity to
    hexose phosphate at the *effective fed* half-saturation. Imposing
    the 1.333 mM F6P half-point in the absence of cellular effectors
    on a whole-cell feed pool would imply enormous unobserved reserve.
    High ATP inhibition, fructose 2,6-bisphosphate and citrate are not
    separately identifiable here. Effective reference absorbs isoforms.
    """
    t = max(0.0, atp) / vc

    def saturation(a):
        return a**0.76 / (0.2756**0.76 + a**0.76)

    activation = effector(adp / vc, amp / vc) / effector(
        reference.cyt_adp / vc, reference.cyt_amp / vc
    )
    return (
        2.0
        * v**2.18
        / (1.0 + v**2.18)
        * saturation(t)
        / saturation(reference.cyt_atp / vc)
        * activation
    )


def ldh_rate(pyr, lac, h, oxidized, k, tetramer_sites, constants):
    """Net reduction fmol/s with LDH equilibrium at buffered proton activity.

    Reversible convenience law uses apparent Kms and a common denominator.
    At substrate-only saturation the forward turnover tends to kcat. At
    equilibrium pyr * h = k * lac * oxidized, regardless of active enzyme.
    This is not a measured reverse turnover. All concentrations in µM.
    """
    turnover, kp, kh = constants
    reverse = k * lac * oxidized
    drive = (pyr * h - reverse) / ((kp + pyr) * (kh + h) + reverse)
    return tetramer_sites * turnover * drive / en.MOLECULES_PER_FMOL


def complexes(A, B, a4, eligible):
    """Allocate distinct mature sites to A4, A3B and B4 equivalents.

    Preserve native LDHA maturation. In the independent remaining pool
    pair available A with B in 3:1 proportions and assign residual B to
    B4. Omit A2B2 and AB3. Subunit-specific activities in A3B are assumed
    additive. No second owner of synthesis or loss is introduced.
    """
    mixed = min(max(0.0, (1.0 - eligible) * A / 3.0), max(0.0, B))
    return a4, mixed, max(0.0, B - mixed) / 4.0


def transport(lactate, pyruvate, bath_l, bath_p, h_ratio, constants, mobility):
    """Dimensionless net outward drive through one proton-linked carrier."""
    kl, kp = constants
    l, p = lactate / kl, pyruvate / kp
    lout, pout = h_ratio * bath_l / kl, h_ratio * bath_p / kp
    den = 1.0 + l + p + lout + pout
    return (l - lout) / den, mobility * (p - pout) / den


def carbon(z):
    return 2.0 * (z[0] + z[1]) + z[2]


@dataclass(frozen=True)
class Flux:
    channel: en.ChannelEnergyFluxes
    pfk: float
    lactate_export: float
    pyruvate_export: float
    pyruvate_oxidation: float
    shuttle: float
    store: float
    release: float
    ldha: float
    ldhb: float
    nad: float
    nadh: float
    external_lactate: float
    external_pyruvate: float
    mct1: float
    mct4: float
    lower_path: lower.Flux | None = None
    amino_acid: "fuel.Oxidation | None" = None
    activated_glucose: bool = False
    gap_fmol: float = 0.0

    @property
    def net_atp(self):
        f = self.channel.base
        formed = self.lower_path.ATP if self.lower_path is not None else 4.0 * f.glycolysis
        # Activated glucose already paid for UTP regeneration through
        # NME1/2. The original lump pays one equivalent per stored hexose.
        return formed - f.glucose_phosphorylation - self.pfk - (0.0 if self.activated_glucose else self.store)


class Model:
    def __init__(self, p, channel, program, eligible, a4_reference, pathway=None):
        self.p = p
        self.base = base = channel.base
        self.cell_pl = base.parameters.cell_pl
        self.cyt = program.c.cytosol_pl
        self.eligible = eligible
        self.chains = program.chains
        self.ref = ref = program.chains / program.c.size_scale
        self.h_ratio = 10.0 ** (p.ph_in - p.ph_out)
        self.k = apparent_equilibrium(p.ph_in)
        self.q = base.glucose_flux_ref
        self.storage = p.fed_glycogen_pg / RESIDUE_PG
        self.g6 = p.g6p_mM * self.cell_pl
        self.storage_ref = self.storage * BASE_GROWTH / 3600.0
        self.pfk_ref = self.q - self.storage_ref
        self.l_ref = 2.0 * self.pfk_ref * base.carbon.lactate_fraction
        self.shuttle_ref = 2.0 * self.pfk_ref - self.l_ref
        # Complete pyruvate oxidation consumes 2.5 O2, separate from
        # the 0.5 O2 required for oxidation of one cytosolic NADH.
        self.ox_ref = (base.parameters.oxygen_fmol_s - 0.5 * self.shuttle_ref) / 2.5
        self.lactate0 = lc = p.lactate_mM * self.cell_pl
        py = base.initial.pyruvate
        a, m, b = complexes(ref[I["LDHA"]], ref[I["LDHB"]], a4_reference, eligible)

        # Require the HeLa glycolytic flux in a fed prep, then infer
        # necessary free NADH, not a pooled intracellular concentration.
        def required(h):
            x = ldh_rate(
                1e3 * py / self.cyt, 1e3 * lc / self.cyt, h, p.nad_uM, self.k, 4 * a + 3 * m, LDHA
            )
            y = ldh_rate(
                1e3 * py / self.cyt, 1e3 * lc / self.cyt, h, p.nad_uM, self.k, 4 * b + m, LDHB
            )
            return p.ldh_site_fraction * (x + y) - self.l_ref

        self.h_ref = brentq(required, 0.0, 1e5)
        self.occupied_scale = self.cyt * 1.0e-3 * p.redox_buffer
        self.total_nad = (self.h_ref + p.nad_uM) * self.occupied_scale
        self.h0 = self.h_ref * self.occupied_scale
        self.transporter_ids = [I["SLC16A1"], I["SLC16A3"]]
        self.shuttle_ids = [I[k] for k in ("MDH1", "MDH2", "GOT1", "GOT2", "SLC25A11")]
        self.agc_ids = [I["SLC25A12"], I["SLC25A13"]]
        self.agc_ref = ref[self.agc_ids].sum()
        self.mct_flux = 1.0
        influx = self.mct(lc, py, 0.0, 0.0, ref)
        self.mct_flux = self.l_ref / influx[0]
        self.pyr_out_ref = self.mct_flux * influx[1]
        self.bio_ref = 2.0 * self.pfk_ref - self.l_ref - self.ox_ref - self.pyr_out_ref
        if min(self.shuttle_ref, self.ox_ref, self.bio_ref, self.pfk_ref) <= 0.0:
            raise ValueError("Reference fluxes exceed glucose carbon or respiratory capacity")
        # Allocate the two charging costs + one UTP-equivalent storage
        # cost, with lower glycolysis reduced by stored hexose. Infer
        # background ATP use once in the replete reference.
        self.background_adjustment = 4.0 * self.storage_ref / base.other_cyt_demand_ref
        self.path = lower.Model(pathway, self) if pathway is not None else None

    def initial(self):
        z = np.zeros(len(STATE))
        z[:4] = self.g6, self.p.initial_glycogen_pg / RESIDUE_PG, self.lactate0, self.h0
        return z

    def mct(self, lc, py, bl, bp, active):
        p = self.p
        sites1, sites4 = active[self.transporter_ids] * p.surface_fraction
        bound = min(1.0, active[I["BSG"]] / max(1.0, sites1 + sites4))
        sites1 *= bound
        sites4 *= bound
        a, b = transport(
            lc / self.cyt, py / self.cyt, bl, bp, self.h_ratio, MCT1, p.pyruvate_mobility
        )
        c, d = transport(
            lc / self.cyt, py / self.cyt, bl, bp, self.h_ratio, MCT4, p.pyruvate_mobility
        )
        return (
            self.mct_flux * (sites1 * a + sites4 * c),
            self.mct_flux * (sites1 * b + sites4 * d),
            sites1,
            sites4,
        )

    def rates(
        self,
        z,
        e,
        raw,
        protein,
        activity,
        a4,
        hk,
        oxygen,
        bath_l,
        bath_p,
        path_state=None,
        supply=None,
        hk_limit=None,
        residual_fraction=0.0,
        q_respiration=None,
        oxygen_scale=1.0,
        glycogen_factors=None,
        nad_total_adjust_fmol=0.0,
    ):
        """Apply each flux law to the states in this cell, in fmol/s."""
        p, ref = self.p, self.ref
        f = raw.base
        g6, glyc, lc, h = (max(0.0, v) for v in z[:4])
        py = max(0.0, e.pyruvate)
        free = max(0.0, self.total_nad + nad_total_adjust_fmol - h) / self.occupied_scale
        reduced = h / self.occupied_scale
        total = protein * self.chains
        active = total * activity
        relative = active / ref
        # LDHA maturation has a separate state, all other active complexes
        # are inferred from the current total chains. Activity interventions
        # act on catalytic sites without freeing subunits from complexes.
        a, m, b = complexes(total[I["LDHA"]], total[I["LDHB"]], a4, self.eligible)
        P, L = 1.0e3 * py / self.cyt, 1.0e3 * lc / self.cyt
        va = (
            ldh_rate(P, L, reduced, free, self.k, (4 * a + 3 * m) * activity[I["LDHA"]], LDHA)
            * p.ldh_site_fraction
        )
        vb = (
            ldh_rate(P, L, reduced, free, self.k, (4 * b + m) * activity[I["LDHB"]], LDHB)
            * p.ldh_site_fraction
        )
        lac_out, py_out, mct1, mct4 = self.mct(lc, py, bath_l, bath_p, active)
        # Effective malate-aspartate shuttle. Amount of a complete pathway
        # scales with the least available step. AGC isoforms are alternatives.
        # No claim about separately clamped malate or aspartate in SC03.
        chain_factor = min(
            np.min(relative[self.shuttle_ids]), active[self.agc_ids].sum() / self.agc_ref
        )
        cap = p.shuttle_capacity
        drive = cap * reduced / ((cap - 1.0) * self.h_ref + reduced)
        accept = en.oxygen_capacity(e, self.base, oxygen) * oxygen_scale
        atp_share = 1.0
        params = self.base.parameters
        oxygen_yield = params.atp_per_oxygen
        if q_respiration is not None:
            # Replace the effective fed yield and conditional oxygen share.
            # The former value already included losses. Do not discount it twice.
            oxygen_yield = q_respiration.ATP_per_O2
            residual_fraction = q_respiration.residual_fraction
            accept *= q_respiration.respiratory_scale
        if supply is not None:
            # ATP5F1A (alpha, three per complex) is an assembly proxy.
            # Basal effective ATP/O2 already absorbs proton conductance.
            # Interpolate from fed OCR to the observed residual fraction
            # when synthase activity is lost. That residual can oxidize
            # NADH but earns no ATP. No second credit for the same O2.
            coupled = supply.synthesis
            available_ocr = coupled + residual_fraction * max(0.0, 1.0 - coupled)
            atp_share = coupled / available_ocr if available_ocr else 0.0
            accept *= available_ocr
        shuttle = min(self.shuttle_ref * chain_factor * drive, 2.0 * accept)
        if supply is not None:
            shuttle = min(shuttle, supply.got_budget)
        pyr_scale = py / self.base.initial.pyruvate
        py_cap = 2.0 * self.ox_ref * pyr_scale
        amino = None if supply is None else supply.allocate(accept, shuttle, py_cap)
        gln_ox = 0.0 if amino is None else amino.oxygen
        oxidize = min(py_cap, max(0.0, accept - 0.5 * shuttle - gln_ox) / 2.5)
        oxygen_carbon = 0.5 * shuttle + 2.5 * oxidize
        fuel = max(0.0, e.reserve_oxygen_equivalent)
        available = (
            params.reserve_capacity_multiple
            * params.oxygen_fmol_s
            * fuel
            / (0.1 * self.base.initial.reserve_oxygen_equivalent + fuel)
        )
        reserve = min(max(0.0, accept - oxygen_carbon - gln_ox), available)
        # Glucokinase investment, storage and mobilization. G6P is an
        # interconverting G6P/F6P-equivalent. Product inhibition of HK and
        # the next step is assumed. It prevents infinite phosphate trapping.
        v = g6 / self.g6
        primed = max(0.0, e.phosphorylated_glucose) / self.base.initial.phosphorylated_glucose
        if self.path is not None:
            forms = self.path.speciate(e, path_state)
            primed = forms.fbp / self.base.initial.phosphorylated_glucose
        inhibit = (p.hk_product_ratio + 1.0) / (p.hk_product_ratio + v)
        hk_scale = hk * inhibit
        if hk_limit is not None and f.glucose_phosphorylation > 0.0:
            hk_scale = min(hk_scale, hk_limit / f.glucose_phosphorylation)
        hk_rate = f.glucose_phosphorylation * hk_scale
        atp = max(0.0, e.cyt_atp)
        adp = max(0.0, e.cyt_adp)
        vc = params.cell_pl * (1.0 - params.matrix_volume_fraction)
        a_atp = en._bounded_activity(atp, params.atp_half_mM * vc, self.base.initial.cyt_atp)
        a_adp = en._bounded_activity(adp, params.adp_half_mM * vc, self.base.initial.cyt_adp)
        feedback = p.pfk_product_feedback
        drive = 2.0 * v / (1.0 + v) * a_atp
        if p.pfkp_response:
            alternative = pfkp(v, atp, adp, max(0.0, e.cyt_amp), self.base.initial, vc)
            drive += p.pfkp_response * (alternative - drive)
        pfk = (
            self.pfk_ref
            * relative[I["PFKP"]]
            * drive
            * (1.0 + feedback)
            / (1.0 + feedback * primed)
        )
        # A defined adjustment to measured store, no infinite reservoir.
        # PYGL activation follows reduced free intracellular glucose.
        starvation = max(0.0, 1.0 - max(0.0, e.free_glucose) / self.base.initial.free_glucose)
        release = (
            (p.mobilization_fmol_s * relative[I["PYGL"]] * starvation * glyc / self.storage)
            if self.storage
            else 0.0
        )
        store = (
            max(0.0, self.storage_ref + p.synthesis_h * (self.storage - glyc) / 3600.0)
            * min(relative[I["GYG1"]], relative[I["GYS1"]])
            * 2.0
            * v
            / (1.0 + v)
            * (a_atp if glycogen_factors is None else 1.0)
            * (1.0 - starvation)
        )
        if glycogen_factors is not None:
            # UDP-Glc supplies the sugar. G6P remains a regulatory input
            # and ATP enters only through the explicit nucleotide steps.
            store *= glycogen_factors[0]
            release *= glycogen_factors[1]
        # GAPDH reaction extents create one NADH per triose. PGK and PK
        # separately debit ADP when intermediate storage is enabled.
        steps = None
        if self.path is not None:
            steps = self.path.flux(
                forms,
                e,
                free,
                reduced,
                relative[I["GAPDH"]],
                relative[I["PGK1"]],
                relative[I["PKM"]],
            )
            lower_hexose = 0.5 * steps.gap
        else:
            aldolysis = p.lower_saturation * primed / (p.lower_saturation - 1.0 + primed)
            gap = free / (GAPDH_NAD_K + free) * (GAPDH_NAD_K + p.nad_uM) / p.nad_uM
            lower_hexose = (
                self.pfk_ref
                * aldolysis
                * a_adp
                * min(gap * relative[I["GAPDH"]], relative[I["PGK1"]], relative[I["PKM"]])
            )
        updated = replace(
            f,
            glucose_phosphorylation=hk_rate,
            glycolysis=lower_hexose,
            lactate=va + vb,
            pyruvate_biosynthesis=self.bio_ref * pyr_scale,
            oxygen_from_glucose=oxygen_carbon,
            oxygen_from_reserve=reserve,
            oxygen_from_glutamine=gln_ox,
            mitochondrial_atp=oxygen_yield * atp_share * (oxygen_carbon + reserve + gln_ox),
            other_cyt_atp_to_adp=f.other_cyt_atp_to_adp * (1.0 - self.background_adjustment),
        )
        if supply is not None:
            updated = supply.regulate(updated)
        channel = en.ChannelEnergyFluxes(updated, raw.matrix_hk_atp * hk_scale)
        return Flux(
            channel,
            pfk,
            lac_out,
            py_out,
            oxidize,
            shuttle,
            store,
            release,
            va,
            vb,
            free,
            reduced,
            bath_l,
            bath_p,
            mct1,
            mct4,
            steps,
            amino,
            glycogen_factors is not None,
            forms.gap if self.path is not None else 0.0,
        )


def derivative(e, z, f, growth, cells, *, pgm_to_g6p_h=None, nadh_input_h=0.0):
    """Account for the additional states and adjust the old priming debit.

    The energy derivative assumes both priming ATPs are spent by HK.
    Replace the second by PFK and add the UTP equivalent to replenish
    glycogen. Export and complete oxidation remove counted carbons.
    """
    h = f.channel.base
    de = np.asarray(en.channel_energy_derivative(e, f.channel))
    correction = f.net_atp - h.glycolytic_atp_net
    de[0] += correction
    de[1] -= correction
    de[7] = f.pfk - h.glycolysis
    de[8] = (
        (2.0 * h.glycolysis if f.lower_path is None else f.lower_path.pk)
        - h.lactate
        - f.pyruvate_export
        - f.pyruvate_oxidation
        - h.pyruvate_biosynthesis
    )
    # Extra derivatives in units per h. Growth offsets using effective
    # NAD+ replenishment maintain a constant total exchangeable pool.
    g6, glyc, lc, reduced = z[:4]
    if f.activated_glucose != (pgm_to_g6p_h is not None):
        raise ValueError("Storage and activated-glucose supply must use the same route")
    hexose_change = (
        3600.0 * (h.glucose_phosphorylation + f.release - f.store - f.pfk)
        if pgm_to_g6p_h is None else 3600.0 * (h.glucose_phosphorylation - f.pfk) + pgm_to_g6p_h
    )
    dz = np.array(
        (
            hexose_change - growth * g6,
            3600.0 * (f.store - f.release) - growth * glyc,
            3600.0 * (h.lactate - f.lactate_export) - growth * lc,
            3600.0 * (2.0 * h.glycolysis - h.lactate - f.shuttle) - growth * reduced + nadh_input_h,
            3.6 * cells * f.pyruvate_export,
            3.6 * cells * f.pyruvate_oxidation,
            7200.0 * h.glycolysis + nadh_input_h,
            3600.0 * h.lactate,
            3600.0 * f.shuttle,
            growth * reduced,
            3600.0 * f.store,
            3600.0 * f.release,
            growth * glyc,
        )
    )
    return de * 3600.0, dz
