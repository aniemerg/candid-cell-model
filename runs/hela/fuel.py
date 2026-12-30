"""Oxygen-limited glutamine use in a growing HeLa culture.

Rates are fmol/cell/s, except where stated. fast mitochondrial access is
represented by equal aqueous concentrations in the cytosol and matrix. A
single amino acid stock has two partitions. Protein, nutrient and adenylate
equations share the actual rate of elongation. Unmodelled solutes are open
boundaries. See calibration/hela/data/glutamine for provenance and caveats.
"""

from dataclasses import dataclass, fields, replace
from math import isfinite

import numpy as np

from .energetics import MOLECULES_PER_FMOL
from . import metabolism as met

# Program appends eight explicit genes ahead of the bulk cohorts.
EXTRA = met.EXTENDED[len(met.EXTRA) :]
NEW = tuple(g for g, _ in EXTRA)
I = {g: i for i, g in enumerate((*met.GENES, *NEW))}
STATE = (
    "gln_fmol",
    "glu_fmol",
    "glutamine_in_pmol",
    "GLS_pmol",
    "ammonium_pmol",
    "aspartate_out_pmol",
    "glutamate_loss_pmol",
    "gln_co2_pmol",
    "protein_gln_pmol",
    "protein_glu_pmol",
    "gln_oxygen_pmol",
    "amide_nitrogen_pmol",
    "gln_oxygen_fmol",
)
J = {s: i for i, s in enumerate(STATE)}

# Piva and McEvoy-Bowe, PMID 9443077. Measured cytoplasmic concentrations.
GLN, GLU = 11.3, 22.2
# Liu et al. IJMS 2022 Fig 3d, doi 10.3390/ijms23020989. HeLa TKG0331,
# 21% oxygen, medium replaced daily, approximate net use per 10^6 per min.
# 1 nmol per million cells = 1 fmol per cell. Includes non-GLS consumption.
UPTAKE = 0.90 / 60
# Street et al. 1993 Table 1, doi 10.1042/bj2910485. S3, 2 mM Gln.
# Effective fmol/s for 250 pg reference protein, no claim of cellular Vmax.
GLS, GLUD, GOT = (v * 0.250 / 60 for v in (5.0, 25.0, 206.0))
# Glutamine and glutamate fractions of synthesized and retired amino acids.
# Explicit coarse assumptions, used symmetrically, no other amino acid closure.
Q_SHARE, E_SHARE = 0.045, 0.070
# Borrowed assay Kms for glutamine, mM. See PMC5094305, discussion, refs
# 12 and 39. No measurements of these human carriers in this culture.
K1, K2 = 0.3, 1.7


@dataclass(frozen=True)
class Parameters:
    # Street homogenate, scaled by relative GLS chains, or recombinant
    # GAC/KGA × absolute chains. "high" replaces the GLS abundance using
    # the largest normalized development estimate while retaining 250 pg.
    capacity: str = "extract"
    effective_gls: float = 0.75
    full_fraction: float = 0.10
    oxygen_preference: float = 0.25
    glutamate_loss_s: float = 0.0004
    uptake_scale: float = 1.0
    accumulation_limit: float = 30.0
    finite: bool = False
    # Optional demand response in addition to the original ATP saturation.
    # The exponent and obligatory share are exploratory, not binding constants.
    feedback: float = 0.0
    maintenance: float = 0.25
    # Sensitivity to product inhibition using an assay IC50, not a Ki.
    product_inhibition: bool = False
    # The original scenario assigned Liu net consumption to the 2 mM
    # Street medium. Wako 041-29775 used by Liu contains 584 mg/L or
    # ~4 mM glutamine. Set this separately from the simulated bath.
    # Nominal formulation, ignoring serum dilution, degradation and change
    # during the sampling interval. See data/exchange/README.md.
    uptake_reference_mM: float = 2.0

    def __post_init__(self):
        if self.capacity not in ("extract", "gac", "kga", "high"):
            raise ValueError("Select an extract or chain-based glutaminase capacity")
        if not all(
            isfinite(getattr(self, k.name)) and getattr(self, k.name) >= 0
            for k in fields(self)
            if k.name != "capacity"
        ):
            raise ValueError("Check nonnegative fuel inputs")
        if (
            max(self.full_fraction, self.oxygen_preference, self.maintenance, self.effective_gls)
            > 1
            or self.accumulation_limit * self.uptake_reference_mM <= GLN
        ):
            raise ValueError("Invalid fraction or insufficient assumed accumulation ratio")


@dataclass(frozen=True)
class Supply:
    bath: float
    uptake: float
    gls: float
    amide: float
    glutamate_loss: float
    glutamine_use: float
    glutamate_use: float
    synthesis: float
    exchange: float
    kinase: float
    adaptation: float
    elon: float
    ast_capacity: float
    glud_capacity: float
    preference: float
    got_budget: float
    # Optional recycling through the explicit intracellular NH4 stock.
    # Both rates use the same fmol per cell per second as GLS.
    glul: float = 0.
    ammonium_export: float | None = None

    def allocate(self, capacity, shuttle, pyruvate):
        """One oxygen budget shared by redox transfer and both fuels.

        Give a small share to amino acids in replete medium. When pyruvate
        supply falls, offer unused respiratory capacity to glutamate before
        endogenous reserves. No ATP credit if oxygen is absent.
        """
        available = max(0.0, capacity - 0.5 * shuttle)
        # Each cytosolic NADH shuttled can require a GOT2 turnover.
        truncated = min(self.ast_capacity, max(0.0, self.got_budget - shuttle))
        potential = 1.5 * truncated + 4.5 * self.glud_capacity
        desired = min(potential, max(self.preference * capacity, available - 2.5 * pyruvate))
        oxygen = min(available, desired)
        scale = oxygen / potential if potential else 0.0
        return Oxidation(truncated * scale, self.glud_capacity * scale)

    def regulate(self, flux):
        """Reserve an ATP share for maintenance. AK and ANT use the same stocks."""
        scale = self.elon
        return replace(
            flux,
            adenylate_kinase_forward=flux.adenylate_kinase_forward * self.kinase,
            ant_export=flux.ant_export * self.exchange,
            translation_atp_to_amp=flux.translation_atp_to_amp * scale,
            translation_atp_to_adp=flux.translation_atp_to_adp * scale,
            residues_s=flux.residues_s * scale,
            other_cyt_atp_to_adp=flux.other_cyt_atp_to_adp * self.adaptation,
        )


@dataclass(frozen=True)
class Oxidation:
    # Net carbon, oxygen and nitrogen stoichiometries. The truncated route
    # is Glu + 1.5 O2 -> Asp + CO2 + water (GOT2 coupled to OAA return).
    # The full oxidation lump is Glu + 4.5 O2 -> 5 CO2 + NH3 + 3 waters.
    # No separate ATP bonus. The common effective P/O absorbs GTP exchange.
    aspartate: float = 0.0
    deamination: float = 0.0

    @property
    def oxygen(self):
        return 1.5 * self.aspartate + 4.5 * self.deamination


def net_transport(outside, inside, accum, sites):
    """Net system A uptake with a reversible concentration gradient.

    Bröer et al., PMC4933233, supports SNAT1/2 for net acquisition.
    ASCT2 (SLC1A5) is expressed and treated only as isotope exchange,
    with no net influx ascribed to symmetric Gln/Gln transactions.
    Equal turnover per SNAT chain is assumed, as is an effective Na+
    gradient. The pump cost is included in background ATP use unless
    the caller replaces it with active Na/K transport.
    """
    back = inside / accum
    return sum(
        n * (outside - back) / (half + outside + back)
        for n, half in zip(sites, (K1, K2), strict=True)
    )


def precursor_saturation(q, g):
    """Effective precursor constraint for translation without explicit charging."""
    return min(1.0, q / (0.1 + q) * (GLN + 0.1) / GLN, g / (0.1 + g) * (GLU + 0.1) / GLU)


class Model:
    def __init__(self, p, program, energy):
        self.p = p
        self.ref = program.chains / program.c.size_scale
        self.t = [I["SLC38A1"], I["SLC38A2"]]
        self.transport = (
            p.uptake_scale
            * UPTAKE
            / net_transport(p.uptake_reference_mM, GLN, p.accumulation_limit, self.ref[self.t])
        )
        self.vol_m = energy.parameters.cell_pl * energy.parameters.matrix_volume_fraction
        self.vol_c = program.c.cytosol_pl
        self.vol = self.vol_c + self.vol_m
        self.atp0 = energy.initial.cyt_atp
        self.chains = program.chains
        self.losses = program.chains * program.length * program.intrinsic / 3600
        self.mt_loss = program.mt_residues * program.mt.intrinsic / 3600

    def initial(self):
        state = np.zeros(len(STATE))
        state[:2] = GLN * self.vol, GLU * self.vol
        return state

    def offer(self, state, bath, protein, mt, activity, e, base, *, charged=False, gradients=None):
        p = self.p
        q, g = np.maximum(state[:2], 0.0) / self.vol
        active = protein * activity * self.chains
        rel = active / self.ref
        # l05_snat1 and l06_snat2. One sodium per system-A uptake.
        # Resolve only the Na component of the original driving ratio.
        outside, inside = (bath, q) if gradients is None else (bath * gradients[1], q * gradients[0])
        uptake = self.transport * net_transport(outside, inside, p.accumulation_limit, active[self.t])
        # Crane et al. doi 10.1016/j.jbc.2026.113091. WT human isoforms,
        # 50 mM Pi. In the effective arm chain abundance tracks relative
        # capacity only. The ~2k development estimate cannot confer the
        # measured homogenate rate with the measured molecular turnover.
        kcat, K, h, ic50 = (7.0, 3.8, 1.2, 4.1) if p.capacity == "kga" else (16.0, 2.9, 1.1, 5.3)
        maximum = (
            GLS * rel[I["GLS"]]
            if p.capacity == "extract"
            else kcat * active[I["GLS"]] / MOLECULES_PER_FMOL
        )
        gls = p.effective_gls * maximum * q**h / (K**h + q**h)
        if p.product_inhibition:
            gls /= 1 + g / ic50
        # Recognize gln/glu in actual protein demand and recycle degraded
        # residues. The size of the non-protein amide demand is assumed.
        saturation = precursor_saturation(q, g)
        response = min(1.0, max(0.0, e.cyt_atp) / self.atp0) ** p.feedback
        adaptation = p.maintenance + (1 - p.maintenance) * response
        synthesis = base.residues_s * saturation * response / MOLECULES_PER_FMOL
        recovered = (protein @ self.losses + mt * self.mt_loss) / MOLECULES_PER_FMOL
        q_net, g_net = (share * (synthesis - recovered) for share in (Q_SHARE, E_SHARE))
        amide = 0.05 * synthesis
        # Normalize a concentration-limited respiratory offer to the
        # fed glutamate stock. Use relative GOT2 and GLUD1, allowing both
        # to reach their own lysate capacity but never duplicate one
        # turnover between the redox shuttle and the truncated cycle.
        sat = g / (2.0 + g)
        full = p.full_fraction
        # Define the mixture on a substrate basis before O2 allocation.
        # Total eligible pool is 1/4 of the smaller lysate capacity.
        throughput = 0.25 * min(GLUD, GOT) * sat
        ast = (1.0 - full) * throughput * rel[I["GOT2"]]
        glud = full * throughput * rel[I["GLUD1"]]
        return Supply(
            bath,
            uptake,
            gls,
            amide,
            g * self.vol * p.glutamate_loss_s,
            q_net,
            g_net,
            rel[I["ATP5F1A"]],
            rel[I["SLC25A5"]],
            rel[I["AK1"]],
            adaptation,
            response if charged else saturation * response,
            ast,
            glud,
            p.oxygen_preference,
            GOT * rel[I["GOT2"]],
        )


def derivative(state, supply, ox, cells, growth):
    s = supply
    out = np.empty(len(state))
    out[0] = 3600 * (s.uptake - s.gls - s.amide - s.glutamine_use) - growth * state[0]
    out[1] = (
        3600
        * (s.gls + s.amide - s.glutamate_use - s.glutamate_loss - ox.aspartate - ox.deamination)
        - growth * state[1]
    )
    out[0] += 3600 * s.glul
    out[1] -= 3600 * s.glul
    # Amide-N transfer releases the residual carbon skeleton as glutamate.
    out[2:-1] = (
        3.6
        * cells
        * np.array(
            (
                s.uptake,
                s.gls,
                s.gls + ox.deamination if s.ammonium_export is None else s.ammonium_export,
                ox.aspartate,
                s.glutamate_loss,
                ox.aspartate + 5 * ox.deamination,
                s.glutamine_use,
                s.glutamate_use,
                ox.oxygen,
                s.amide,
            )
        )
    )
    out[-1] = 3600 * ox.oxygen
    return out


def observe(model, state, supply, ox, cells, initial_cells):
    a = dict(zip(STATE, state, strict=True))
    q, g = (cells * state[:2] - initial_cells * model.initial()[:2]) / 1000.0
    net_q = a["glutamine_in_pmol"] - a["protein_gln_pmol"] - q
    net_g = -a["protein_glu_pmol"] - a["glutamate_loss_pmol"] - g
    a.update(
        glutamine_mM=supply.bath,
        intracellular_gln_mM=state[0] / model.vol,
        intracellular_glu_mM=state[1] / model.vol,
        gln_in_fmol_h=3600 * supply.uptake,
        gls_fmol_h=3600 * supply.gls,
        ast_glu_fmol_h=3600 * ox.aspartate,
        glud_fmol_h=3600 * ox.deamination,
        gln_oxygen_fmol_h=3600 * ox.oxygen,
        gln_carbon_error_pmol=5 * (net_q + net_g) - 4 * a["aspartate_out_pmol"] - a["gln_co2_pmol"],
        nitrogen_error_pmol=2 * net_q
        + net_g
        - a["aspartate_out_pmol"]
        - a["ammonium_pmol"]
        - a["amide_nitrogen_pmol"],
        glutamine_error_pmol=net_q - a["GLS_pmol"] - a["amide_nitrogen_pmol"],
        demand_factor=supply.adaptation,
        translation_nutrient_factor=supply.elon,
    )
    return a


def responsive(cfg, *, finite=None):
    """Condition on abundant adenylates and apply the paired-dose revision.

    Choe et al., doi:10.1016/j.bpj.2025.03.037 Data S1, nominal 25 mM glucose
    HeLa whole-cell mM, multiplied by pL for fmol. Use this as an alternate
    *initial condition*. The independent Zhao measurements remain available.
    After seeing Wang Fig 2c, a linear factor on ATP-sensitive clients gave
    the lowest mean response error omitting both treatments at each of the
    three lower glucose doses. That is internal development evidence only.
    """
    atp, adp, amp = (
        v * cfg.energy.cell_pl for v in (4.108364215074745, 0.4700754947172376, 0.19094658940993774)
    )
    energy = replace(cfg.energy, atp_fmol=atp, adp_fmol=adp, amp_fmol=amp)
    f = cfg.fuel or Parameters()
    return replace(
        cfg,
        energy=energy,
        fuel=replace(f, feedback=1.0, finite=cfg.finite_glucose if finite is None else finite),
    )
