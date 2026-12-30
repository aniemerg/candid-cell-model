"""Cytosolic HeLa tubulin assembly, lattice turnover and transport tracks.

Amounts are in cytosol-equivalent µM (HeLa U). A paired tubulin and a
lattice tubulin each contain one delivered alpha and one delivered beta
chain. Their parent expression and delivery cohorts retain the chain
inventory. Prefoldin and CCT are the existing shared folding route
(l01_tubulin_prefoldin/l12_tubulin_cct) and pay their ATP there.
"""

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq


# Pool competent isotypes by alpha/beta class. Native purified HeLa
# tubulin (PMID 12207023) had about 80:20 beta-I:beta-IV, while the
# frozen proteomics cohorts come from other preparations. Use their
# exact chain stocks without assigning isotype-specific lattice hazards.
ALPHA = (
    ("TUBA1A", "Q71U36"), ("TUBA1B", "P68363"), ("TUBA1C", "Q9BQE3"),
    ("TUBA4A", "P68366"), ("TUBA8", "Q9NY65"),
)
BETA = (
    ("TUBB", "P07437"), ("TUBB2A", "Q13885"), ("TUBB2B", "Q9BVA1"),
    ("TUBB3", "Q13509"), ("TUBB4A", "P04350"), ("TUBB4B", "P68371"),
    ("TUBB6", "Q9BUF5"),
)
GENES = (*ALPHA, *BETA,
         ("TBCA", "O75347"), ("TBCB", "Q99426"), ("TBCC", "Q15814"),
         ("TBCD", "Q9BTW9"), ("TBCE", "Q15813"), ("ARL2", "P36404"),
         ("TUBG1", "P23258"), ("TUBGCP2", "Q9BSJ2"), ("TUBGCP3", "Q96CW5"),
         ("TUBGCP4", "Q9UGJ1"), ("TUBGCP5", "Q96RT8"), ("TUBGCP6", "Q96RT7"),
         ("MAP4", "P27816"), ("STMN1", "P16949"), ("KIF16B", "Q96L93"))
STAGES = ("paired_tubulin_u", "polymerized_tubulin_u")
PAIRED, POLYMER = range(len(STAGES))
INDEX = {name: index for index, name in enumerate(STAGES)}


@dataclass(frozen=True)
class Parameters:
    # Yeast TBC-DEG/alpha-beta/TBCC in vitro apparent GTPase rate 1.85/min
    # (doi:10.7554/eLife.08811 Fig. 3). Borrow the scale, assuming at most
    # half of turnovers productively pair newly delivered human chains.
    pairing_turnover_h: float = 1.85 * 60.0 * 0.50
    pairing_chain_half_u: float = 0.40
    free_dimer_breakup_h: float = 0.06
    # Optional exact protein/positive RNA cohorts replace these limited
    # availability assumptions. Values are in U of competent protein.
    tbce_boundary_u: float = 0.15
    tubgcp5_boundary_u: float = 0.007
    # Effective bulk E-site occupancy with GDP competition. Use assumed
    # nucleotide midpoints, distinct from the nucleotide pool calibration.
    gtp_half_mM: float = 0.025
    gdp_half_mM: float = 0.030
    # Use l06_ift74's soluble/polymer partition with a target fraction
    # of 0.55 in growing interphase. Interphase MAP-rich cultured lines
    # show exchange half-times around 9–11 min (PMC2116362 / PMC2114424).
    # Use 10 min and infer a fed assembly rate at the chosen fraction.
    polymer_reference_fraction: float = 0.55
    exposed_polymer_half_life_h: float = 10.0 / 60.0
    # Rapid lattice protection and soluble sequestration (l01_map4,
    # PMC2708860). Pool cell-cycle/phosphorylation dependence into
    # assumed accessible fractions, without extra ATP charges.
    map4_accessible_fraction: float = 0.50
    map4_kd_u: float = 0.20
    stmn1_accessible_fraction: float = 0.25
    stmn1_dimer_kd_u: float = 2.0
    stmn1_free_half_u: float = 1.0
    stmn1_catastrophe_gain: float = 1.0
    # Apparent alpha-beta encounters with persistent lattice ends.
    # Reserve 25% of baseline extension for other nucleation routes.
    extension_seed_baseline: float = 0.25
    # Activity of KIF16B-dependent rapid endosomal return. Assume 35%
    # of the control rapid return needs this motor arm and charge one
    # ATP per 8-nm step for a 0.8-µm path on 32 receptor sites per vesicle.
    fast_recycling_motor_fraction: float = 0.35
    motor_atp_half_mM: float = 0.10
    motor_atp_per_receptor: float = 100.0 / 32.0
    track_half_reference: float = 0.40
    repartition_h: float = 12.0


@dataclass(frozen=True)
class TrackAvailability:
    paired_u: float
    polymer_u: float
    track_scale: float
    transferrin_rapid_scale: float
    transferrin_motor_fraction: float


@dataclass(frozen=True)
class MicrotubuleFlux:
    dstate_h: np.ndarray
    gtp_to_gdp_fmol_h: float
    phosphate_released_fmol_h: float
    gtp_bound_net_fmol_h: float
    gdp_bound_net_fmol_h: float
    bound_guanine_fmol: float
    track_scale: float
    transferrin_rapid_scale: float
    transferrin_motor_fraction: float
    readouts: dict[str, float]


def _saturation(value, half):
    return value / (value + half)


def _bound(a, b, kd):
    root = math.sqrt((a - b) ** 2 + kd * (2.0 * (a + b) + kd))
    return 2.0 * a * b / (a + b + kd + root)


class Microtubules:
    stages = STAGES
    size = len(STAGES)

    def __init__(self, program, *, reference_u, reference_atp_mM, reference_gtp_mM,
                 reference_gdp_mM, reference_adp_mM=0.10, reference_amp_mM=0.01,
                 parameters=Parameters()):
        self.p = p = parameters
        self.fmol_per_u = program.c.cytosol_pl / 1000.0
        self.copies_per_u = program.c.copies_per_u
        self._intrinsic = program.intrinsic
        indices = {gene: idx for idx, gene in enumerate(program.names)}
        self._alpha = tuple((gene, indices[gene]) for gene, _ in ALPHA if gene in indices)
        self._beta = tuple((gene, indices[gene]) for gene, _ in BETA if gene in indices)
        self._tbce_live = "TBCE" in indices
        self._gcp5_live = "TUBGCP5" in indices
        ref = self._chains(reference_u)
        alpha, beta, self._reference_rings, core = self._resources(ref)
        loss = self._pair_loss(ref, alpha, beta, self._intrinsic)
        growth = program.c.growth
        gtp = self._gtp_gate(reference_gtp_mM, reference_gdp_mM)

        def pair_balance(paired):
            return (self._associate(alpha, beta, 1.0, 1.0, paired, gtp, core)
                    - (loss + growth + p.free_dimer_breakup_h * (1.0 - p.polymer_reference_fraction)) * paired)

        maximum = min(alpha, beta)
        paired = brentq(pair_balance, 0.0, maximum) if maximum > 0.0 else 0.0
        polymer = p.polymer_reference_fraction * paired
        self._initial = np.array((paired, polymer))
        self._reference_polymer = polymer
        self._reference_motor = self._motor(ref, reference_atp_mM, reference_adp_mM, reference_amp_mM)
        self._reference_motor_present = self._reference_motor > 0.0
        soluble, _, _, erosion = self._substrates(paired, polymer, ref)
        required = erosion + (loss + growth) * polymer
        self._extend_h = required / (soluble * gtp) if soluble * gtp > 0.0 else 0.0
        self.reference_gtp_to_gdp_fmol_h = (2.0 * self._associate(
            alpha, beta, 1.0, 1.0, paired, gtp, core) + required) * self.fmol_per_u
        self.reference_bound_guanine_fmol = 2.0 * paired * self.fmol_per_u

    @staticmethod
    def _chains(amounts):
        return {gene: max(0.0, float(amounts.get(gene, 0.0))) for gene, _ in GENES}

    def _resources(self, c):
        alpha = sum(c[gene] for gene, _ in self._alpha)
        beta = sum(c[gene] for gene, _ in self._beta)
        # Human gamma-TuRC spoke counts from l12_tubg1/l01_tubgcp5.
        # MZT/NEDD1 recruitment and the noncentrosomal fraction are
        # absorbed into the effective mapping between rings and ends.
        gcp5 = c["TUBGCP5"] if self._gcp5_live else self.p.tubgcp5_boundary_u
        rings = min(c["TUBG1"] / 14.0, c["TUBGCP2"] / 5.0, c["TUBGCP3"] / 5.0,
                    c["TUBGCP4"] / 2.0, gcp5, c["TUBGCP6"])
        tbce = c["TBCE"] if self._tbce_live else self.p.tbce_boundary_u
        core = min(c["TBCA"], c["TBCB"], c["TBCC"], c["TBCD"], c["ARL2"], tbce)
        return alpha, beta, rings, core

    def _pair_loss(self, c, alpha, beta, intrinsic):
        # Mix the admitted isoforms by their delivered share. Dimer
        # membership ends when either chain retires. The survivor returns
        # to the inferred monomer fraction and the expression owner
        # charges each chain's own loss once.
        alpha_h = sum(c[g] * intrinsic[i] for g, i in self._alpha) / alpha if alpha > 0.0 else 0.0
        beta_h = sum(c[g] * intrinsic[i] for g, i in self._beta) / beta if beta > 0.0 else 0.0
        return alpha_h + beta_h

    def _gtp_gate(self, gtp, gdp):
        return _saturation(max(0.0, gtp),
                           self.p.gtp_half_mM * (1.0 + max(0.0, gdp) / self.p.gdp_half_mM))

    def _associate(self, alpha, beta, alpha_active, beta_active, paired, gtp, core):
        p = self.p
        return (p.pairing_turnover_h * core * _saturation((alpha - paired) * alpha_active, p.pairing_chain_half_u)
                * _saturation((beta - paired) * beta_active, p.pairing_chain_half_u) * gtp)

    def _substrates(self, paired, polymer, c):
        p = self.p
        soluble = paired - polymer
        stathmin = p.stmn1_accessible_fraction * c["STMN1"]
        sequestered = min(soluble, 2.0 * stathmin, _bound(soluble, 2.0 * stathmin, p.stmn1_dimer_kd_u))
        map4 = min(polymer, _bound(polymer, p.map4_accessible_fraction * c["MAP4"], p.map4_kd_u))
        stmn_free = stathmin - 0.5 * sequestered
        destabilization = 1.0 + p.stmn1_catastrophe_gain * _saturation(stmn_free, p.stmn1_free_half_u)
        erosion = math.log(2.0) / p.exposed_polymer_half_life_h * (polymer - map4) * destabilization
        return soluble - sequestered, sequestered, map4, erosion

    def _motor(self, c, atp, adp, amp):
        atp, adp, amp = (max(0.0, value) for value in (atp, adp, amp))
        nucleotides = atp + adp + amp
        charge = (atp + 0.5 * adp) / nucleotides if nucleotides > 0.0 else 0.0
        return c["KIF16B"] * _saturation(atp, self.p.motor_atp_half_mM) * charge

    def _track(self, paired, polymer, competent, active, atp, adp, amp):
        p = self.p
        available_lattice = polymer * competent
        track = (_saturation(available_lattice, p.track_half_reference * self._reference_polymer)
                 * (1.0 + p.track_half_reference)) if self._reference_polymer > 0.0 else 1.0
        # HeLa KIF16B RNAi delays rapid transferrin recycling from
        # Rab5-positive early endosomes (doi:10.1016/j.cell.2005.02.017).
        # Apply this scale to the original direct return arm only.
        if self._reference_motor_present and self._reference_polymer > 0.0:
            motor = self._motor(active, atp, adp, amp) / self._reference_motor
            assisted = p.fast_recycling_motor_fraction * min(2.0, motor * track)
            rapid = 1.0 - p.fast_recycling_motor_fraction + assisted
            return TrackAvailability(paired, polymer, track, rapid, assisted / rapid if rapid > 0.0 else 0.0)
        return TrackAvailability(paired, polymer, track, 1.0, 0.0)

    def initial(self):
        return self._initial.copy()

    def flux(self, state, *, totals_u, active_u, atp_mM, adp_mM, amp_mM,
             gtp_mM, gdp_mM, growth_h, intrinsic_loss_scale=None):
        tot = self._chains(totals_u)
        act = self._chains(active_u)
        alpha, beta, _, _ = self._resources(tot)
        a, b, rings, core = self._resources(act)
        competence_a = min(1.0, a / alpha) if alpha > 0.0 else 0.0
        competence_b = min(1.0, b / beta) if beta > 0.0 else 0.0
        track_competence = competence_a * competence_b
        raw_paired, raw_polymer = np.maximum(0.0, state)
        paired = min(raw_paired, alpha, beta)
        polymer = min(raw_polymer, paired)
        gtp = self._gtp_gate(gtp_mM, gdp_mM)
        intr = self._intrinsic if intrinsic_loss_scale is None else self._intrinsic * intrinsic_loss_scale
        pair_loss = self._pair_loss(tot, alpha, beta, intr)
        association = self._associate(alpha, beta, competence_a, competence_b, paired, gtp, core)
        usable, sequestered, protected, erosion = self._substrates(paired, polymer, act)
        breakup = self.p.free_dimer_breakup_h * (paired - polymer)
        # Correct a disproportional fall in either parent, for example an
        # acute delivery intervention. Repair excess paired and polymer
        # states together so the lattice remains a subset.
        repair_paired = self.p.repartition_h * (raw_paired - paired)
        repair_polymer = self.p.repartition_h * (raw_polymer - polymer)
        ring_support = (2.0 * _saturation(rings, self._reference_rings)
                        if self._reference_rings > 0.0 else 1.0)
        seed_floor = self.p.extension_seed_baseline
        extension = self._extend_h * usable * gtp * track_competence * (
            seed_floor + (1.0 - seed_floor) * ring_support
        )
        dissociation = breakup + pair_loss * paired + repair_paired
        dstate = np.array((association - dissociation - growth_h * raw_paired,
                           extension - erosion - pair_loss * polymer - growth_h * raw_polymer - repair_polymer))

        # l12_tbce resolves ARL2- and beta-site hydrolysis in productive
        # dimer assembly. Each lattice addition completes one exchange
        # and beta-site hydrolysis (doi:10.7554/eLife.08811). The cap is
        # short-lived so aggregate lattice turnover is charged on entry.
        # A persistent pair carries one alpha-site GTP and one mostly
        # GDP beta-site equivalent. Return both upon pair retirement.
        scale = self.fmol_per_u
        transfer = (2.0 * association + extension) * scale
        binding = (association - dissociation) * scale
        bound_guanylate = 2.0 * raw_paired * scale
        track = self._track(paired, polymer, track_competence, act, atp_mM, adp_mM, amp_mM)
        return MicrotubuleFlux(
            dstate, transfer, transfer, binding, binding, bound_guanylate,
            track.track_scale, track.transferrin_rapid_scale, track.transferrin_motor_fraction,
            {"mtubulin_alpha_total_u": alpha, "mtubulin_beta_total_u": beta,
             "mtubulin_paired_u": paired, "mtubulin_soluble_u": paired - polymer,
             "mtubulin_lattice_u": polymer, "mtubulin_map4_protected_u": protected,
             "mtubulin_stathmin_sequestered_u": sequestered, "mtubulin_gturc_u": rings,
             "mtubulin_polymer_length_um": polymer * self.copies_per_u * 0.008 / 13.0,
             "mtubulin_pairing_u_h": association, "mtubulin_extension_u_h": extension,
             "mtubulin_erosion_u_h": erosion, "mtubulin_gtp_to_gdp_fmol_h": transfer,
             "mtubulin_bound_guanylate_fmol": bound_guanylate, "mtubulin_track_factor": track.track_scale,
             "mtubulin_transferrin_rapid_factor": track.transferrin_rapid_scale},
        )

    def transferrin_atp_fmol_h(self, flux, *, rapid_return_u_h):
        return (max(0.0, rapid_return_u_h) * flux.transferrin_motor_fraction
                * self.p.motor_atp_per_receptor * self.fmol_per_u)
