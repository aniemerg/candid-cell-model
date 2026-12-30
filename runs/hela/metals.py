"""Shared, finite media for exchangeable zinc and non-transferrin iron.

Borrow ZnT1's apparent 0.40 µM Zn midpoint and 15.13 nmol/min/mg
transport rate from human proteoliposomes (doi:10.1248/bpb.b25-00624).
The latter is about 50/h per 55.3 kDa chain, with two sites per dimer
as in l08_znt1. One effective pH-dependent rate absorbs the buffered ion
gradient and membrane environment.

Borrow a common 2 µM midpoint from mouse ZIP14 in Xenopus oocytes
(Pinilla-Tenas et al., PMID 21653899, PMC3191563). Zn inhibits Fe(II)
transport. The reciprocal competition, weak reverse rates, equal inside
midpoints and the fraction at the surface are scenario assumptions.
Fe is the accessible reduced fraction of the existing NTBI pool. The
effective rates absorb reduction, pH and other medium conditions. Mn,
Co and Cd are potential competing substrates outside this experiment.

Cofactors owns cytosolic exchangeable zinc and binding to its clients.
MatrixIron and Transferrin own the NTBI bath, cytosolic labile iron and
the iron exchange and cell-loss ledgers. This module owns the zinc bath
and its elemental ledgers and calculates the shared transporter fluxes.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np

from .turnover import GROWTH_H_INV


GENES = (("SLC30A1", "Q9Y6M5"), ("SLC39A14", "Q15043"))
STAGES = ("bath_zinc_pmol", "zinc_medium_exchange_pmol", "zinc_cell_loss_pmol")
BATH_ZINC, ZINC_EXCHANGE, ZINC_CELL_LOSS = range(len(STAGES))


@dataclass(frozen=True)
class MetalFlux:
    dstate_h: np.ndarray
    zinc_fmol_h: float
    zinc_derivative_fmol_h: float
    iron_u_h: float
    readouts: dict[str, float]


class Metals:
    """ZnT1 efflux and ZIP14 competition on delivered chain equivalents."""

    stages: ClassVar[tuple[str, ...]] = STAGES

    def __init__(self, cytosol_pl, *, reference_u, reference_zinc_fmol,
                 reference_free_zinc_nM=0.5, reference_cyt_labile_iron_u=0.5,
                 reference_bath_iron_nM=80.0, reference_iron_u_h=0.40 * 80.0 / 90.0,
                 reference_growth_h=GROWTH_H_INV, initial_zinc_nM=50.0,
                 reference_bath_zinc_nM=50.0, surface_fraction=0.5,
                 znt1_turnover_h=50.0, zip_zinc_turnover_h=None,
                 zip_iron_turnover_h=None, zinc_reverse_fraction=0.05,
                 iron_reverse_fraction=0.05):
        if not math.isfinite(cytosol_pl) or cytosol_pl <= 0.0:
            raise ValueError("Require positive cytosolic volume")
        amounts = (reference_zinc_fmol, reference_free_zinc_nM,
                   reference_cyt_labile_iron_u, reference_bath_iron_nM,
                   reference_iron_u_h, reference_growth_h, initial_zinc_nM,
                   reference_bath_zinc_nM, znt1_turnover_h)
        if not all(math.isfinite(amount) and amount >= 0.0 for amount in amounts):
            raise ValueError("Require finite nonnegative metal and reference amounts")
        fractions = (surface_fraction, zinc_reverse_fraction, iron_reverse_fraction)
        if not all(0.0 <= fraction <= 1.0 for fraction in fractions):
            raise ValueError("Require surface and reverse fractions in [0, 1]")

        self.fmol_per_u = cytosol_pl / 1000.0
        self.initial_zinc_nM = initial_zinc_nM
        self.surface_fraction = surface_fraction
        self.znt1_turnover_h = znt1_turnover_h
        self.zinc_reverse_fraction = zinc_reverse_fraction
        self.iron_reverse_fraction = iron_reverse_fraction

        ref_zinc_uM = reference_free_zinc_nM / 1000.0
        zinc_drive, iron_drive = self._zip_drives(
            reference_bath_zinc_nM / 1000.0, reference_bath_iron_nM / 1000.0,
            ref_zinc_uM, reference_cyt_labile_iron_u)
        ref_zip_u = self._surface_u(reference_u, "SLC39A14")
        ref_znt1_u_h = self._znt1_efflux(reference_u, ref_zinc_uM)
        # Match reference Zn dilution and the earlier HeLa NTBI flux once.
        # Live expression, growth and medium then set the resulting fluxes.
        zinc_target_u_h = (reference_growth_h * reference_zinc_fmol / self.fmol_per_u
                           + ref_znt1_u_h)
        self.zip_zinc_turnover_h = self._turnover(
            zip_zinc_turnover_h, zinc_target_u_h, ref_zip_u * zinc_drive, "Zn")
        self.zip_iron_turnover_h = self._turnover(
            zip_iron_turnover_h, reference_iron_u_h, ref_zip_u * iron_drive, "Fe")

    @staticmethod
    def _turnover(override_h, target_u_h, active_drive_u, name):
        if override_h is not None:
            if not math.isfinite(override_h) or override_h < 0.0:
                raise ValueError(f"Require finite nonnegative ZIP14 {name} turnover")
            return float(override_h)
        if target_u_h == 0.0:
            return 0.0
        if active_drive_u <= 0.0:
            raise ValueError(f"Require positive ZIP14 {name} reference uptake drive")
        return target_u_h / active_drive_u

    @staticmethod
    def _volume(medium_ml):
        if not math.isfinite(medium_ml) or medium_ml <= 0.0:
            raise ValueError("Require positive bath volume")
        return float(medium_ml)

    def _surface_u(self, active_u, gene):
        return self.surface_fraction * max(0.0, float(active_u.get(gene, 0.0)))

    def _znt1_efflux(self, active_u, zinc_uM):
        return (self._surface_u(active_u, "SLC30A1") * self.znt1_turnover_h
                * zinc_uM / (0.40 + zinc_uM))

    def _zip_drives(self, bath_zinc_uM, bath_iron_uM, cyt_zinc_uM, cyt_iron_uM):
        # One occupancy denominator for a single operational site per chain.
        midpoint_uM = 2.0
        denominator_uM = (midpoint_uM + bath_zinc_uM + bath_iron_uM
                          + cyt_zinc_uM + cyt_iron_uM)
        zinc_drive = (bath_zinc_uM - self.zinc_reverse_fraction * cyt_zinc_uM) / denominator_uM
        iron_drive = (bath_iron_uM - self.iron_reverse_fraction * cyt_iron_uM) / denominator_uM
        return zinc_drive, iron_drive

    def initial(self, *, medium_ml):
        return np.asarray([self.initial_zinc_nM * self._volume(medium_ml), 0.0, 0.0])

    def feed(self, state, *, medium_ml, add_zinc_nM=0.0, wash=False,
             replacement_zinc_nM=None):
        """Mix a dose or replace the bath, recording signed net zinc addition."""
        volume = self._volume(medium_ml)
        replacement = self.initial_zinc_nM if replacement_zinc_nM is None else replacement_zinc_nM
        if not all(math.isfinite(amount) and amount >= 0.0
                   for amount in (add_zinc_nM, replacement)):
            raise ValueError("Require finite nonnegative zinc dose and replacement concentration")
        bath = float(state[BATH_ZINC])
        # For a wash, record the amount removed and delivered as a single net exchange.
        next_bath = (replacement * volume if wash else bath) + add_zinc_nM * volume
        state[BATH_ZINC] = next_bath
        state[ZINC_EXCHANGE] += next_bath - bath

    def flux(self, state, *, active_u, zinc_fmol, free_zinc_nM, iron_bath_pmol,
             cyt_labile_iron_u, growth_h, death_h, cells, medium_ml):
        volume = self._volume(medium_ml)
        bath_zinc, medium_exchange, lost_zinc = map(float, state)
        bath_zinc_nM = max(0.0, bath_zinc) / volume
        bath_iron_nM = max(0.0, iron_bath_pmol) / volume
        cyt_zinc_uM = max(0.0, free_zinc_nM) / 1000.0
        zinc_drive, iron_drive = self._zip_drives(
            bath_zinc_nM / 1000.0, bath_iron_nM / 1000.0,
            cyt_zinc_uM, max(0.0, cyt_labile_iron_u))
        zip_u = self._surface_u(active_u, "SLC39A14")
        zip_zinc_fmol_h = zip_u * self.zip_zinc_turnover_h * zinc_drive * self.fmol_per_u
        znt1_zinc_fmol_h = self._znt1_efflux(active_u, cyt_zinc_uM) * self.fmol_per_u
        net_zinc_fmol_h = zip_zinc_fmol_h - znt1_zinc_fmol_h
        iron_u_h = zip_u * self.zip_iron_turnover_h * iron_drive

        zinc_fmol = max(0.0, float(zinc_fmol))
        live_cells_per_thousand = max(0.0, float(cells)) / 1000.0
        living_zinc_pmol = zinc_fmol * live_cells_per_thousand
        zinc_derivative = net_zinc_fmol_h - growth_h * zinc_fmol
        dbath = -net_zinc_fmol_h * live_cells_per_thousand
        dlost = death_h * living_zinc_pmol
        # A per-live-cell stock is diluted by growth. Death flows into the
        # loss ledger through the changing number of cells in the well.
        return MetalFlux(
            np.asarray([dbath, 0.0, dlost]), net_zinc_fmol_h, zinc_derivative, iron_u_h,
            {"bath_zinc_nM": bath_zinc_nM,
             "bath_zinc_pmol": bath_zinc,
             "zip14_zinc_fmol_h": zip_zinc_fmol_h,
             "znt1_zinc_fmol_h": znt1_zinc_fmol_h,
             "zip14_iron_u_h": iron_u_h,
             "zip14_surface_u": zip_u,
             "znt1_surface_u": self._surface_u(active_u, "SLC30A1"),
             "living_exchangeable_zinc_pmol": living_zinc_pmol,
             "zinc_medium_exchange_pmol": medium_exchange,
             "zinc_cell_loss_pmol": lost_zinc,
             "zinc_elemental_total_pmol": bath_zinc + living_zinc_pmol + lost_zinc - medium_exchange})
