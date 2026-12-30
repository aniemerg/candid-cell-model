"""Finite elemental iron supplied to respiratory Fe–S and heme sites.

Intracellular iron is in HeLa U per live cell. Bath amounts and the signed
bath exchange are pmol per well. Transferrin owns the complete iron balance.
The bridges debit both cytosolic consumers proportionally, preserve bound
iron through feeding, and count one elemental Fe per unit throughout.
"""

from dataclasses import dataclass
import math

import numpy as np


STAGES = (
    "matrix_labile_iron_u",
    "matrix_fe_s_iron_u",
    "matrix_heme_iron_u",
    "background_iron_pmol",
    "background_iron_exchange_pmol",
)
INDEX = {name: i for i, name in enumerate(STAGES)}


def _share(capacity, requested):
    demand = sum(requested)
    fraction = min(1.0, capacity / demand) if demand > 0.0 else 1.0
    return tuple(value * fraction for value in requested)


@dataclass(frozen=True)
class MatrixIronSites:
    fe_s_capacity_u: float = 0.0
    heme_capacity_u: float = 0.0
    fe_s_turnover_h: float = 0.018123002
    heme_turnover_h: float = 0.018123002
    fe_s_loading_scale: float = 0.0
    heme_loading_scale: float = 0.0
    mitoferrin_u: float = 0.0


@dataclass(frozen=True)
class MatrixIronContents:
    labile_u: float
    fe_s_bound_u: float
    heme_bound_u: float

    @property
    def intracellular_u(self):
        return self.labile_u + self.fe_s_bound_u + self.heme_bound_u


@dataclass(frozen=True)
class MatrixIronFlux:
    dstate_h: np.ndarray
    ferritin_u_h: float
    imported_u_h: float
    background_u_h: float
    lost_u_h: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class MatrixIron:
    # Cultured rat hepatocytes had 12.2 ± 4.9 µM mitochondrial chelatable
    # iron using RPA (PMID 11829750). At the HeLa reference (0.94 pL cytosol
    # and ~0.24 pL matrix), 0.75 U gives ~2.9 µM in matrix. The smaller
    # amount is an assumed, available fraction in this HeLa scenario.
    initial_matrix_labile_u: float = 0.75
    initial_fe_s_fraction: float = 1.0
    initial_heme_fraction: float = 1.0
    # Gibco high-glucose DMEM formulation 11965 lists 0.1 mg/L ferric
    # nitrate nonahydrate (~0.25 µM Fe). Assume 80 nM is an effective
    # accessible non-transferrin bath fraction in this preparation. The
    # model bounds background uptake at 0.40 U/h per cell, with a 10 nM
    # apparent midpoint. This is a separate finite medium pool and can be
    # set to zero for a zero-added-iron blank or depletion condition.
    background_iron_nM: float = 80.0
    background_u_h: float = 0.40
    background_half_nM: float = 10.0
    # RHEA:28486, l01_iron and l03_slc25a37. Borrow 4 µM apparent Fe
    # Km (turtle Mfrn1, reconstituted proteoliposomes, PMC5846140 Fig. 3)
    # as a common cytosolic midpoint. Coexpression and turnover of
    # SLC25A28 (Q96A46) and SLC25A37 (Q9NYZ2) use HeLa expression. Use an
    # assumed 2/min per active carrier, encompassing IMS delivery.
    import_half_u: float = 4.0
    carrier_turnover_h: float = 120.0
    # Assume matrix labile iron limits net onward import when loading is
    # slow. The replaceable 2 U half-effect is ~8 µM at the matrix volume.
    matrix_import_half_u: float = 2.0
    # l01_iron's two pool equivalents per illustrative 10 min. Treat
    # 12/h as an assumed common mobilization limit in either live pool.
    cyt_mobilization_h: float = 12.0
    matrix_mobilization_h: float = 12.0
    # Effective loading at spare sites. l01_niaufx and l03_fech place
    # Fe into the clusters and porphyrin through distinct machinery. Assume
    # supplied sulfur, porphyrin, reductant and membrane energetics here.
    matrix_half_u: float = 0.25
    fe_s_loading_h: float = 2.0
    heme_loading_h: float = 3.0
    excess_release_h: float = 3.0
    # Effective recovery into the same labile pool after turnover. Heme
    # ring catabolism and products downstream of cellular exit are lumped.
    recovery_fraction: float = 1.0

    def __post_init__(self):
        nonnegative = (
            self.initial_matrix_labile_u, self.background_iron_nM, self.background_u_h,
            self.carrier_turnover_h, self.cyt_mobilization_h, self.matrix_mobilization_h,
            self.fe_s_loading_h, self.heme_loading_h, self.excess_release_h,
        )
        fractions = (self.initial_fe_s_fraction, self.initial_heme_fraction, self.recovery_fraction)
        half_amounts = (
            self.import_half_u, self.matrix_half_u, self.matrix_import_half_u, self.background_half_nM,
        )
        if not all(math.isfinite(v) and v >= 0.0 for v in nonnegative) or not all(
            math.isfinite(v) and v > 0.0 for v in half_amounts
        ) or not all(0.0 <= v <= 1.0 for v in fractions):
            raise ValueError("Matrix iron requires physical amounts, rates, midpoints and fractions")

    def initial(self, sites, *, medium_ml):
        sites = sites or MatrixIronSites()
        return np.array((
            self.initial_matrix_labile_u,
            self.initial_fe_s_fraction * sites.fe_s_capacity_u,
            self.initial_heme_fraction * sites.heme_capacity_u,
            self.background_iron_nM * medium_ml,
            0.0,
        ))

    def wash(self, state, *, medium_ml):
        """Reset the bath iron and record its signed material exchange."""
        replacement = self.background_iron_nM * medium_ml
        state[4] += replacement - state[3]
        state[3] = replacement

    def flux(
        self, state, *, sites, cyt_labile_u, ferritin_request_u_h, growth_h,
        pmol_per_u, medium_ml, chemistry, non_tf_u_h=None,
    ):
        labile, fe_s, heme, bath, _ = state
        # A disconnected respiratory client neither creates new vacancies
        # nor sheds its existing sites. The basal bath remains finite.
        if sites is None:
            sites = MatrixIronSites(max(0.0, fe_s), max(0.0, heme))
        cyt_fe = max(0.0, cyt_labile_u)
        matrix_fe = max(0.0, labile)
        bath_nM = max(0.0, bath) / medium_ml
        background = chemistry * (self.background_u_h * bath_nM / (self.background_half_nM + bath_nM)
                                  if non_tf_u_h is None else non_tf_u_h)
        matrix_access = self.matrix_import_half_u / (self.matrix_import_half_u + matrix_fe)
        import_request = (chemistry * self.carrier_turnover_h * sites.mitoferrin_u * matrix_access
                          * cyt_fe / (self.import_half_u + cyt_fe))
        ferritin, imported = _share(self.cyt_mobilization_h * cyt_fe, (ferritin_request_u_h, import_request))

        occupancy = chemistry * matrix_fe / (self.matrix_half_u + matrix_fe)
        fs_request = (self.fe_s_loading_h * sites.fe_s_loading_scale * occupancy
                      * max(0.0, sites.fe_s_capacity_u - fe_s))
        heme_request = (self.heme_loading_h * sites.heme_loading_scale * occupancy
                        * max(0.0, sites.heme_capacity_u - heme))
        into_fe_s, into_heme = _share(self.matrix_mobilization_h * matrix_fe, (fs_request, heme_request))
        # Growth is separate from turnover. In a shrinking stoichiometric
        # capacity, release excess cofactor over a finite time as an
        # assumed recovery from newly orphaned sites.
        exit_fe_s = (sites.fe_s_turnover_h * fe_s
                     + self.excess_release_h * max(0.0, fe_s - sites.fe_s_capacity_u))
        exit_heme = (sites.heme_turnover_h * heme
                     + self.excess_release_h * max(0.0, heme - sites.heme_capacity_u))
        recovered = self.recovery_fraction * (exit_fe_s + exit_heme)
        lost = exit_fe_s + exit_heme - recovered
        dstate = np.array((
            imported + recovered - into_fe_s - into_heme - growth_h * labile,
            into_fe_s - exit_fe_s - growth_h * fe_s,
            into_heme - exit_heme - growth_h * heme,
            -background * pmol_per_u,
            0.0,
        ))
        return MatrixIronFlux(dstate, ferritin, imported, background, lost, {
            **{f"tf_{name}": amount for name, amount in zip(STAGES, state, strict=True)},
            "tf_matrix_import_u_h": imported,
            "tf_background_iron_in_u_h": background,
            "tf_matrix_fe_s_loading_u_h": into_fe_s,
            "tf_matrix_heme_loading_u_h": into_heme,
            "tf_matrix_iron_recovered_u_h": recovered,
        })
