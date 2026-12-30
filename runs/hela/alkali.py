"""Finite Na and K transport across the plasma membrane.

Combine the l10_nak reaction, l08_atp1b3, l08_atp1a3 and the mutually
exclusive l08_fxyd3/5 modifiers with HeLa reference kinetics. Use the
measured HeLa cohorts instead of adding each optional pump supply. The
FXYD6-specific gain in l10_nak is inapplicable without a matched FXYD6
chain. Surface-accessible protein U uses the HeLa cytosolic volume.
Amounts are fmol/cell and pmol/well, with concentrations in mM. This is
a compartment balance at fixed potential and buffered H and Cl. It
cannot predict depolarization, pH changes or osmotic volume responses.
"""

from dataclasses import dataclass

import numpy as np


GENES = (
    ("ATP1A1", "P05023"), ("ATP1A3", "P13637"), ("ATP1B1", "P05026"), ("ATP1B3", "P54709"),
    ("FXYD3", "Q14802"), ("FXYD5", "Q96DB9"), ("SLC9A1", "P19634"), ("CHP1", "Q99653"),
    ("SLC12A6", "Q9UHW9"), ("KCNMA1", "Q12791"),
)
CARGO = tuple(g for g, _ in GENES if g != "CHP1")
STAGES = ("na_fmol", "k_fmol", "na_bath_pmol", "k_bath_pmol", "na_lost_pmol", "k_lost_pmol",
          "na_added_pmol", "k_added_pmol", "bk_open_fraction")


@dataclass(frozen=True)
class Flux:
    dstate_h: np.ndarray
    atp_to_adp_fmol_h: float
    readouts: dict


def _gate(na, k, half_na, half_k):
    # l08_fxyd3 activation powers two and one. 19.5 mM cytosolic
    # sodium from ouabain-sensitive Rb influx in HeLa (PMID 6466673).
    # 2 mM extracellular potassium from HeLa uptake, Fig. 5 text,
    # doi:10.1111/j.1476-5381.1981.tb10426.x.
    return na**2 / (half_na**2 + na**2) * k / (half_k + k)


class Alkali:
    # Scenario concentrations. 15 mM Na borrows the attached-cell
    # control scale in doi:10.1113/expphysiol.1987.sp003063. Use 140
    # mM K within the ~100–200 mM range discussed in PMC8973254.
    # Rounded DMEM-like bath at fixed volume, not a medium assay.
    reference = np.array((15., 140.))
    medium = np.array((140., 5.4))

    def __init__(self, reference_u, *, cytosol_pl, medium_ml, cells, atp_mM, growth_h,
                 system_a_fmol_h, aa_ions_fmol_h):
        self.vc = cytosol_pl
        self.vb = 1.e6 * medium_ml
        self.initial_cell = self.reference * self.vc
        self.initial_bath = self.medium * self.vb
        self.initial_live = cells * self.initial_cell / 1000.
        # PMIDs 1176541, 2429342. K content turns over about once
        # per hour in 28 h-doubling HeLa. Assign this gross replacement
        # to the pump as an upper scenario and normalize the enzyme
        # turnover only here. Two K enter per ATP hydrolysis.
        self.reference_atp_to_adp_fmol_h = pump = self.initial_cell[1] / 2.
        self.turnover_h = pump / self._drive(reference_u, 15., 5.4, atp_mM)[0]
        self.bk_open = self._open(.1)
        gate = self.bk_open / (1. + self.bk_open)
        self.start = np.r_[self.initial_cell, self.initial_bath, np.zeros(4), gate]
        nhe, kcc, bk = self._other(reference_u, gate, 15., 140., 140., 5.4)
        # Set the unresolved passive conductances once. The actual pump
        # and all carrier reversals then respond to a common gradient.
        na, k = aa_ions_fmol_h
        self.na_leak = (3*pump + growth_h*self.initial_cell[0] - system_a_fmol_h - na - nhe) / (140. - 15.)
        self.k_leak = (2*pump - growth_h*self.initial_cell[1] + k - kcc - bk) / (140. - 5.4)
        if min(self.na_leak, self.k_leak) < 0:
            raise ValueError("Active transport cannot support the reference leak")

    def _drive(self, c, na, k, atp):
        # Rapid stoichiometric assignment. Alpha3 can use beta1 only.
        # The remaining beta1 and beta3 compete for alpha1 in proportion
        # to their availability. Assume half of delivered complexes are
        # surface accessible. One FXYD at most per alpha1 beta1.
        a1, a3, b1, b3 = (max(0., c[g]) for g in ("ATP1A1", "ATP1A3", "ATP1B1", "ATP1B3"))
        p31 = min(a3, b1)
        b1 -= p31
        share = min(1., a1 / (b1 + b3)) if b1 + b3 else 0.
        p11, p13 = b1 * share, b3 * share
        f3, f5 = max(0., c["FXYD3"]), max(0., c["FXYD5"])
        fraction = min(1., p11 / (f3 + f5)) if f3 + f5 else 0.
        f3, f5 = f3 * fraction, f5 * fraction
        bare = max(0., p11 - f3 - f5) + p13
        effective = bare * _gate(na, k, 19.5, 2.)
        # Equal short/long split assumed for unresolved FXYD3 isoforms,
        # donor's 25% shift (PMID 17077088). Transfer MDCK FXYD5 shifts
        # (PMID 18263667). Alpha3 borrows the reconstituted FXYD6-bound
        # half points from PMID 36075933, with no FXYD6 rate gain.
        effective += .5 * f3 * (_gate(na, k, 19.5*1.25, 2.5) + _gate(na, k, 19.5*.75, 2.))
        effective += 2. * f5 * _gate(na, k, 19.5/2., 2./.4)
        effective += p31 * _gate(na, k, 9.2, .4)
        # Assume 0.3 mM apparent ATP half point.
        atp = max(0., atp)
        return (.5 * self.vc / 1000 * effective * atp / (.3 + atp),
                .5 * p11, .5 * p13, .5 * p31, .5 * f3, .5 * f5)

    @staticmethod
    def _open(ca):
        # l03_bk, 1 µM half response at fixed clamp. The open fraction
        # relaxes with a 10 min illustrative channel time scale.
        return .05 + ca / (1. + ca)

    def _other(self, c, opened, na, k, no, ko):
        # l08_nhe1, l12b_nhe1_chp1. One CHP per site, Ca-loaded CHP
        # treated as constitutive (2 nM Kd in complex, PMID 15035633).
        # Balanced H activities, 41.5 mM Na midpoint (PMID 11532004).
        # Unresolved Akt/RSK marking, 50/s effective turnover assumed.
        nhe = min(max(0., c["SLC9A1"]), max(0., c["CHP1"]))
        sodium = 50.*3600 * nhe * (no - na) / (no + na + 41.5)
        # l09_kcc1_spak discusses human KCC3b (PMID 34031912). K-Cl
        # efflux uses a buffered Cl gradient and an assumed effective
        # rate of 3/s per delivered SLC12A6. No phospho-SPAK inference.
        chloride = 3.*3600 * max(0., c["SLC12A6"]) * (k - ko) / (k + ko + 40.)
        # Four delivered KCNMA1 chains per BK pore as in l03_bk.
        # Assume 1e5 ions/s per open pore at the reference gradient.
        channel = 1.e5*3600 * max(0., c["KCNMA1"]) / 4 * opened * (k - ko) / (140. - 5.4)
        return np.array((sodium, chloride, channel)) * self.vc / 1000

    def wash(self, state):
        state[6:8] += self.initial_bath - state[2:4]
        state[2:4] = self.initial_bath

    def gradients(self, state):
        na, k, no, ko = np.maximum(0., state[:4])
        return (na / self.initial_cell[0], no / self.initial_bath[0],
                k / self.initial_cell[1], ko / self.initial_bath[1])

    def flux(self, state, *, active_u, system_a_fmol_h, aa_ions_fmol_h, atp_mM,
             calcium_uM, cells, growth_h, death_h):
        na, k = np.maximum(0., state[:2]) / self.vc
        no, ko = np.maximum(0., state[2:4]) / self.vb
        drive, p11, p13, p31, f3, f5 = self._drive(active_u, na, ko, atp_mM)
        pump = drive * self.turnover_h
        opened = min(1., max(0., state[8]))
        nhe, kcc, bk = self._other(active_u, opened, na, k, no, ko)
        na_leak, k_leak = self.na_leak * (no - na), self.k_leak * (k - ko)
        incoming = np.array((na_leak + nhe + system_a_fmol_h - 3*pump,
                             2*pump - k_leak - kcc - bk)) + aa_ions_fmol_h
        d = np.zeros_like(state)
        d[:2] = incoming - growth_h * state[:2]
        d[2:4] = -incoming * cells / 1000.
        d[4:6] = death_h * state[:2] * cells / 1000.
        d[8] = 6. * (self._open(max(0., calcium_uM)) * (1. - opened) - opened)
        error = ((state[2:4] - self.initial_bath) + state[:2]*cells/1000.
                 - self.initial_live + state[4:6] - state[6:8])
        return Flux(d, pump, dict(
            alkali_na_mM=na, alkali_k_mM=k, alkali_na_bath_mM=no, alkali_k_bath_mM=ko,
            alkali_na_error_pmol=error[0], alkali_k_error_pmol=error[1],
            alkali_a1b1_u=p11, alkali_a1b3_u=p13, alkali_a3b1_u=p31,
            alkali_fxyd3_u=f3, alkali_fxyd5_u=f5,
            alkali_pump_atp_fmol_h=pump, alkali_pump_na_out_fmol_h=3*pump,
            alkali_pump_k_in_fmol_h=2*pump, alkali_system_a_na_in_fmol_h=system_a_fmol_h,
            alkali_na_leak_in_fmol_h=na_leak, alkali_k_leak_out_fmol_h=k_leak,
            alkali_nhe_na_in_fmol_h=nhe, alkali_kcc_k_out_fmol_h=kcc, alkali_bk_k_out_fmol_h=bk,
            alkali_bk_open_fraction=opened, alkali_pump_effective_kcat_s=self.turnover_h/3600.,
        ))
