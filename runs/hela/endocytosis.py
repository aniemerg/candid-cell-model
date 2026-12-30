"""Shared plasma-membrane clathrin uptake service, on the HeLa clock.

The caller owns receptor binding and trafficking. This module grants only the
clathrin-dependent entry request. It creates no receptor or second recycling
pool. Rapid assembly and nucleotide exchange are assumed relative to the
hours-scale stocks. U is the common HeLa amount scale, time is hours.
"""

from dataclasses import dataclass
import math

import numpy as np


# Exact human chain accessions with independent HeLa protein and RNA inputs.
# DNM2 is the ubiquitous dynamin. The donor's neuronal DNM1/3 are not used
# as extra DNM2 sites. GAK is the ubiquitous auxilin homolog, DNAJC6 the
# alternative auxilin. See l11_aak1, l11_mixed_triskelion, l11_auxilin and
# l11_dnm1 for the source mechanisms and their differing cell contexts.
GENES = (
    ("AP2A1", "O95782"), ("AP2A2", "O94973"), ("AP2B1", "P63010"),
    ("AP2M1", "Q96CW1"), ("AP2S1", "P53680"),
    ("CLTC", "Q00610"), ("CLTA", "P09496"), ("CLTB", "P09497"),
    ("DNM2", "P50570"), ("HSPA8", "P11142"),
    ("GAK", "O14976"), ("DNAJC6", "O75061"),
)

# AP2 contains one each of alpha, beta2, mu2 and sigma2. Alpha isoforms
# substitute for one another. A clathrin triskelion contains three heavy
# chains and three light chains, with either light-chain isoform. Count the
# limiting constituent once. Each stage below uses a different chain pool.
STAGES = ("AP2", "clathrin_triskelia", "DNM2", "HSPA8", "auxilin")
AP2_PER_VESICLE = 24.0
TRISKELIA_PER_VESICLE = 60.0
DNM2_PER_NECK = 26.0
HSPA8_PER_VESICLE = 3.0 * TRISKELIA_PER_VESICLE
# Reserve a tenth of delivered Hsc70 for uncoating. The remaining
# molecules are available to the shared cytosolic folding service.
UNCOATING_SHARE = .10

# PMC3996469 reports ~20–25 AP2 per coat. PMC1839968 resolves a
# 36-triskelion small coat; PMC3996469 describes ~1 triskelion/s growth.
# 60 triskelia is an assumed representative coat size. PMC4050719 reports
# ~26 dynamin2 molecules during a ~20-s final phase. PMC3084117 measures
# 3 ATP hydrolyzed per released triskelion in reconstitution. One auxilin
# per vesicle is a catalytic service approximation, not fixed stoichiometry.
SITES_PER_VESICLE = np.array((AP2_PER_VESICLE, TRISKELIA_PER_VESICLE,
                              DNM2_PER_NECK, HSPA8_PER_VESICLE, 1.0))

# BSC1 pits live ~45–60 s (PMC2731173, Cocucci et al., Cell 2012,
# doi:10.1016/j.cell.2012.05.047). This
# is a site service time, not an additional delay on the empirical TFRC
# internalization rate. DNM2 uses the observed 20-s phase. Uncoating delay
# k~0.16/s in reconstitution (PMC3056279) motivates an assumed 6-s effective
# HSPA8/auxilin cycle. Their true exchange and competing client fractions
# are unknown. All pools are accessible upper bounds before calibration.
SERVICE_SECONDS = np.array((60.0, 60.0, 20.0, 6.0, 6.0))


def _sites(active_u):
    a = lambda gene: max(0.0, float(active_u[gene]))
    return np.array((
        min(a("AP2A1") + a("AP2A2"), a("AP2B1"), a("AP2M1"), a("AP2S1")),
        min(a("CLTC"), a("CLTA") + a("CLTB")) / 3.0,
        a("DNM2"), UNCOATING_SHARE * a("HSPA8"), a("GAK") + a("DNAJC6"),
    ))


def _capacity(sites):
    """Maximum vesicles, expressed in U of vesicles per hour."""
    return sites / SITES_PER_VESICLE * (3600.0 / SERVICE_SECONDS)


def _saturation(amount, half):
    amount = max(0.0, float(amount))
    return amount / (amount + half) if half > 0.0 else 0.0


@dataclass(frozen=True)
class EndocytosisFlux:
    granted_u_h: np.ndarray
    entry_scale: np.ndarray
    atp_to_adp_fmol_h: float
    gtp_to_gdp_fmol_h: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class Endocytosis:
    """A reference-calibrated common vesicle service for eligible cargos.

    reference_entry_u_h is the requested reference entry rate at a stated
    ligand exposure. It must be positive even when a no-ligand baseline is
    used. Infer an effective cargo-equivalent load per vesicle from that rate
    and 25% spare capacity. This is a replaceable calibration of the unresolved
    cargo mixture and active site fractions, not a measured TFRC packing
    density. Existing empirical entry kinetics retain their reference rate.
    """

    reference_u: dict[str, float]
    cytosol_pl: float
    reference_entry_u_h: float
    reference_atp_mM: float = 3.0
    reference_gtp_mM: float = 0.5

    def __post_init__(self):
        if not all(math.isfinite(v) and v > 0.0 for v in (
            self.cytosol_pl, self.reference_entry_u_h,
            self.reference_atp_mM, self.reference_gtp_mM,
        )):
            raise ValueError("Endocytic reference rates and volumes must be positive")
        if not all(math.isfinite(float(self.reference_u[g])) and self.reference_u[g] > 0
                   for g, _ in GENES):
            raise ValueError("Endocytic reference needs positive chain amounts")

    @property
    def cargo_per_vesicle(self):
        return 1.25 * self.reference_entry_u_h / min(_capacity(_sites(self.reference_u)))

    def flux(self, *, active_u, requests_u_h, atp_mM, gtp_mM):
        """Grant parallel eligible entry requests in their caller-supplied order.

        The first request may be TFRC, using its bound receptor amount and
        original entry hazard. Other callers must supply only their actual
        clathrin-dependent requests and apply the same grant to their own
        balances. Unmodeled traffic is absorbed into the reference service.
        """
        request = np.maximum(0.0, np.asarray(requests_u_h, dtype=float))
        sites, ref = _sites(active_u), _sites(self.reference_u)
        raw_cap = _capacity(sites)
        cargo = self.cargo_per_vesicle
        cap = float(min(raw_cap) * cargo)

        # Effective association half-points are assumed at one quarter of
        # reference site abundance. A serial harmonic mean makes loss of any
        # required stage slow entry without treating a reusable catalyst as
        # consumed. ATP/GTP half-points (0.1 mM) are scenario parameters for
        # HSPA8 cycling and dynamin service. The shared nucleotide pools own
        # their regeneration. The reference gate is exactly one.
        rel = np.array([_saturation(s, 0.25 * r) / _saturation(r, 0.25 * r)
                        for s, r in zip(sites, ref)])
        stage_gate = (len(rel) / np.sum(1.0 / rel)) if np.all(rel > 0.0) else 0.0
        atp_gate = min(1.0, _saturation(atp_mM, 0.1) /
                       _saturation(self.reference_atp_mM, 0.1))
        gtp_gate = min(1.0, _saturation(gtp_mM, 0.1) /
                       _saturation(self.reference_gtp_mM, 0.1))
        gate = min(1.0, stage_gate) * atp_gate * gtp_gate
        total = float(np.sum(request))
        scale = min(gate, cap * gate / total) if total > 0.0 else gate
        granted = request * scale
        vesicles_u_h = float(np.sum(granted)) / cargo
        # ATP and GTP debits count only granted traffic. One GTP per DNM2
        # subunit per neck is an effective lower-order hydrolysis estimate;
        # repeated dynamin cycles and kinase/phosphatase costs are omitted.
        u_to_fmol = self.cytosol_pl / 1000.0
        readouts = {"vesicles_u_h": vesicles_u_h, "capacity_u_h": cap,
                    "cargo_equivalents_per_vesicle": cargo, "stage_gate": stage_gate,
                    "atp_gate": atp_gate, "gtp_gate": gtp_gate}
        readouts.update({f"{name}_capacity_vesicles_u_h": float(v)
                         for name, v in zip(STAGES, raw_cap)})
        return EndocytosisFlux(
            granted, np.full_like(request, scale),
            vesicles_u_h * HSPA8_PER_VESICLE * u_to_fmol,
            vesicles_u_h * DNM2_PER_NECK * u_to_fmol, readouts,
        )
