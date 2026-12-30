"""Shared soluble PTS1 import on the HeLa Delivery clock.

Each granted passage moves one existing client chain into the matrix and
uses one PEX5 recognition, translocation, tagging and extraction cycle. The
serial steps share the same jobs in a quasi-steady allocation. Rejected
chains stay in their original Delivery wait. The caller owns any maturation
and all client and machinery protein totals.
"""

from dataclasses import dataclass
import math

import numpy as np

from .delivery import DIMER, TETRAMER


# Exact HeLa frozen turnover and transcript rows. Delivery supplies existing
# protein amounts. The membrane peroxins' targeted fractions and turnover
# are effective inputs pending a shared PEX3/PEX19 membrane insertion route.
RECEPTOR = ("PEX5", "P50542")
DOCK = (("PEX13", "Q92968"), ("PEX14", "O75381"))
RING = (("PEX2", "P28328"), ("PEX10", "O60683"), ("PEX12", "O00623"))
MOTOR = (("PEX1", "O43933"), ("PEX6", "Q13608"), ("PEX26", "Q7Z412"),
         ("ZFAND6", "Q6FIF0"))
RESET = ("USP9X", "Q93008")
UBA1 = ("UBA1", "P22314")
E2D = (("UBE2D1", "P51668"), ("UBE2D2", "P62837"), ("UBE2D3", "P61077"))
MACHINERY = (RECEPTOR, *DOCK, *RING, *MOTOR, RESET, UBA1, *E2D)

# l08_pts1, l08_pex5_cat, l07_smarcd1_acox1 and l05_catalase establish
# the donor cargo link. Reactome R-HSA-9033241 lists the human PTS1 pool.
# Direct/receptor evidence includes the CAT monomer (PMID 21976670),
# ACOX1 (PMC4422123), human ACOX3 (PMC9669585), ACOT4 (PMID 16940157),
# HSD17B4 (R-HSA-9033102), HACL1 targeting in HeLa (PMC5380038),
# TYSND1 (R-HSA-9033586), LONP2 dependence (PMC7184925), and PECR
# (PMID 10811639 and the Reactome PTS1 annotation). ACOT8, CROT, DECR2,
# and EHHADH use the human annotated PTS1 routes (R-HSA-9033241).
CARGO = (
    ("CAT", "P04040"), ("ACOX1", "Q15067"), ("ACOX3", "O15254"),
    ("ACOT4", "Q8N9L9"), ("ACOT8", "O14734"), ("CROT", "Q9UKG9"),
    ("DECR2", "Q9NUI1"), ("EHHADH", "Q08426"), ("HACL1", "Q9UJ83"),
    ("HSD17B4", "P51659"), ("LONP2", "Q86WA8"), ("PECR", "Q9BY49"),
    ("TYSND1", "Q2T9J0"),
)
GENES = (*MACHINERY, *CARGO)
TARGETS = frozenset(gene for gene, _ in CARGO)
POST_IMPORT_STEPS = {"CAT": TETRAMER, "ACOX1": DIMER}


def client_routes(genes):
    """Identify eligible peroxisome_entry waits by their compartment."""
    # PTS2, membrane cargo, and unresolved dual-targeting/readthrough
    # cohorts are outside this route. CAT is the matrix-directed baseline
    # case. The stress-induced cytosolic CAT branch (PMID 28760655) needs an
    # independently identified routing fraction before it can be resolved.
    return {gene: "peroxisome" for gene in genes if gene in TARGETS}


@dataclass(frozen=True)
class Parameters:
    enabled: bool = True
    # Rates are effective passages per eligible site per h. The donor
    # l08_pts1 and l08_pex5 caps are 2/T; T is illustrative. Use 12–36/h as
    # replaceable physical scenarios, and lift only to accommodate the
    # reference flux with spare capacity. None are measured HeLa kcats.
    capture_h: float = 12.0
    translocation_h: float = 36.0
    tagging_h: float = 12.0
    extraction_h: float = 36.0
    deubiquitination_h: float = 12.0
    reference_spare: float = 1.20
    # Purified full-length human PEX5 bound the fluorescent YQSKL peptide
    # with Kd 35 nM (PMID 12456682). Use that as an effective capture scale
    # shared by the cargo panel. One HeLa U is cytosol_pl amol, so one U
    # corresponds to 1 μM in the cytosol. Full-length affinities may differ.
    capture_half_u: float = 0.035
    # ATP saturation is an assumed effective value in mM for the motor and
    # E1, not a measured Michaelis constant for the coupled pathway.
    atp_half_mM: float = 0.20
    # ATP-independent import was observed in mammalian cell-free work
    # (PMC2785652). The ATP-dependent extraction and global unfolding of
    # Ub-PEX5 were established in vitro (PMC6065197). One ATP hydrolysis is
    # the conservative donor lower bound. Actual motor steps are unresolved.
    motor_atp_per_passage: float = 1.0

    def __post_init__(self):
        rates = (self.capture_h, self.translocation_h, self.tagging_h,
                 self.extraction_h, self.deubiquitination_h, self.capture_half_u, self.atp_half_mM)
        if any(not math.isfinite(value) or value <= 0.0 for value in rates):
            raise ValueError("PTS1 rate and saturation scales must be finite and positive")
        if not math.isfinite(self.reference_spare) or self.reference_spare < 1.0:
            raise ValueError("PTS1 reference spare must be at least one")
        if not math.isfinite(self.motor_atp_per_passage) or self.motor_atp_per_passage < 1.0:
            raise ValueError("PTS1 motor requires at least one ATP per cycle")


@dataclass(frozen=True)
class ImportFlux:
    multiplier: np.ndarray
    delivered_u_h: np.ndarray
    atp_to_adp_fmol_h: float
    atp_to_amp_fmol_h: float
    ppi_released_fmol_h: float
    readouts: dict[str, float]


class PeroxisomalImport:
    """Allocate existing peroxisome_entry waits through one PTS1 cycle."""

    def __init__(self, names, reference_u, reference_request_u_h, *, cytosol_pl,
                 reference_atp_mM, parameters=Parameters()):
        self.names = tuple(names)
        if set(self.names) - TARGETS or len(set(self.names)) != len(self.names):
            raise ValueError("Expected unique supported PTS1 cargo names")
        if not math.isfinite(cytosol_pl) or cytosol_pl <= 0.0:
            raise ValueError("Expected a positive cytosolic volume in pL")
        if not math.isfinite(reference_atp_mM) or reference_atp_mM <= 0.0:
            raise ValueError("Expected a positive reference ATP concentration in mM")
        self.p = parameters
        self.fmol_per_u = cytosol_pl / 1000.0
        ref_request = self._request(reference_request_u_h)
        ref_sites = self._sites(reference_u)
        self.ref_capture_access = ref_sites[0] / (ref_sites[0] + self.p.capture_half_u)
        eligible = ref_sites * self._atp_permission(reference_atp_mM)
        reference_target = parameters.reference_spare * float(ref_request.sum())
        lower = np.array((parameters.capture_h, parameters.translocation_h, parameters.tagging_h,
                          parameters.extraction_h, parameters.deubiquitination_h))
        required_h = np.divide(reference_target, eligible, out=np.zeros_like(eligible),
                               where=eligible > 0.0)
        self.turnover_h = np.maximum(lower, required_h)
        base = self.flux(ref_request, active_u=reference_u, atp_mM=reference_atp_mM)
        self.reference_atp_to_adp_fmol_h = base.atp_to_adp_fmol_h
        self.reference_atp_to_amp_fmol_h = base.atp_to_amp_fmol_h

    def _request(self, request_u_h):
        request = np.asarray(request_u_h, dtype=float)
        if request.shape != (len(self.names),):
            raise ValueError("PTS1 requests must follow the client name order")
        return np.maximum(0.0, request)

    def _atp_permission(self, atp_mM):
        atp = max(0.0, atp_mM)
        fueled = atp / (atp + self.p.atp_half_mM)
        return np.array((1.0, 1.0, fueled, fueled, 1.0))

    @staticmethod
    def _sites(active_u):
        amount = {gene: max(0.0, float(active_u.get(gene, 0.0))) for gene, _ in MACHINERY}
        # Operational site equivalents. One each of PEX13/14/2/10/12 is
        # the lumped donor l08_pex13/l09_pex12 convention, not a physical
        # pore subunit count. PEX13 and PEX14 organize the translocon
        # (doi:10.1038/s41594-025-01601-w). The 1:1:1 RING roster is borrowed
        # from fungal cryo-EM (PMID 35768507). UBE2D isoforms substitute in
        # the mammalian tagging arm (PMID 24662292; l09_pex5_donor).
        docked = min(amount[gene] for gene, _ in (*DOCK, *RING))
        tagging = min(amount["UBA1"], sum(amount[gene] for gene, _ in E2D))
        # Three chains each of PEX1 and PEX6 per motor (PMC4355278), one
        # effective anchor and adaptor contact (l08_pex5, PMID 21980954).
        motors = min(amount["PEX1"] / 3.0, amount["PEX6"] / 3.0,
                     amount["PEX26"], amount["ZFAND6"])
        # USP9X cleaves the PEX5 thioester in HeLa extract (PMID 22371489).
        return np.array((amount["PEX5"], docked, tagging, motors, amount["USP9X"]))

    def flux(self, request_u_h, *, active_u, atp_mM):
        """Grant pending chain exits and charge actual receptor cycles."""
        wanted = self._request(request_u_h)
        if not self.p.enabled:
            return ImportFlux(np.ones_like(wanted), wanted, 0.0, 0.0, 0.0, {})
        sites = self._sites(active_u)
        capacity = self.turnover_h * sites * self._atp_permission(atp_mM)
        capture = sites[0] / (sites[0] + self.p.capture_half_u)
        capture = min(1.0, capture / self.ref_capture_access) if self.ref_capture_access else capture
        request = float(wanted.sum())
        grant = min(capture, float(capacity.min()) / request) if request else capture
        delivered = wanted * grant
        recycled_u_h = float(delivered.sum())
        recycled_fmol_h = recycled_u_h * self.fmol_per_u
        reads = {
            "pts1_requested_u_h": request,
            "pts1_imported_u_h": recycled_u_h,
            "pts1_grant": grant,
            "pts1_pex5_u": sites[0],
            "pts1_docking_sites_u": sites[1],
            "pts1_anchored_motor_u": sites[3],
            "pts1_cytosolic_receptor_return_u_h": recycled_u_h,
            "pts1_docking_capacity_u_h": capacity[1],
            "pts1_extraction_capacity_u_h": capacity[3],
        }
        # One E1 ligation per cycle consumes ATP, yields AMP + PPi and
        # transiently tags PEX5. Deubiquitination returns the same Ub. The
        # quasi-steady tagged intermediate has zero net Ub demand.
        return ImportFlux(np.full_like(wanted, grant), delivered,
                          self.p.motor_atp_per_passage * recycled_fmol_h,
                          recycled_fmol_h, recycled_fmol_h, reads)
