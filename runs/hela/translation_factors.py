"""Translation capacity from delivered chains in a shared HeLa cell.

Binding and the regulatory reactions use a rapid partition of the
supplied chains. The translation program owns starts, elongation and
GTP use. Separate capacities describe recognition, joining, carrier
recycling and translocation so one depleted activity can matter even
when its reference protein abundance is high.
"""

from dataclasses import dataclass, field
from math import isfinite, sqrt
from types import MappingProxyType
from typing import Mapping


GENES = (
    ("EIF4E", "P06730"), ("EIF4G1", "Q04637"), ("EIF4G3", "O43432"),
    ("EIF4A1", "P60842"), ("EIF4A2", "Q14240"),
    ("EIF4B", "P23588"), ("EIF4H", "Q15056"),
    ("EIF4EBP1", "Q13541"), ("EIF4EBP2", "Q13542"),
    ("EIF3A", "Q14152"), ("EIF3B", "P55884"), ("EIF3C", "Q99613"),
    ("EIF3D", "O15371"), ("EIF3E", "P60228"), ("EIF3F", "O00303"),
    ("EIF3G", "O75821"), ("EIF3H", "O15372"), ("EIF3I", "Q13347"),
    ("EIF3J", "O75822"), ("EIF3K", "Q9UBQ5"), ("EIF3L", "Q9Y262"),
    ("EIF3M", "Q7L2H7"),
    ("EIF2S1", "P05198"), ("EIF2S2", "P20042"), ("EIF2S3", "P41091"),
    ("EIF2B1", "Q14232"), ("EIF2B2", "P49770"), ("EIF2B3", "Q9NR50"),
    ("EIF2B4", "Q9UI10"), ("EIF2B5", "Q13144"), ("EIF1", "P41567"),
    ("EIF1AX", "P47813"), ("EIF5", "P55010"), ("EIF5B", "O60841"),
    ("EEF1A1", "P68104"), ("EEF1A2", "Q05639"), ("EEF1B2", "P24534"),
    ("EEF1D", "P29692"), ("EEF1G", "P26641"), ("EEF2", "P13639"),
    ("EIF5A", "P63241"), ("DHPS", "P49366"), ("DOHH", "Q9BU89"),
    ("EEF2K", "O00418"), ("PPM1A", "P35813"), ("PPM1B", "O75688"),
    ("PRKAA1", "Q13131"), ("PRKAA2", "P54646"), ("PRKAB1", "Q9Y478"),
    ("PRKAB2", "O43741"), ("PRKAG1", "P54619"), ("PRKAG2", "Q9UGJ0"),
)
# HeLa protein counts are the frozen Dolgalev inputs. EEF1A1
# (ENSG00000156508.17), EEF1G (ENSG00000254772.9), EIF2S3
# (ENSG00000130741.10) and EIF3C (ENSG00000184110.14) use the exact
# ENCODE ENCSR000CPR HeLa-S3 RNA entries from ENCFF068HUH/ENCFF217SNF.
# EIF2S2 (ENSG00000125977) has a unique Nagaraj match in the RNA freeze.
# Protein joins use the accession above, independent of RNA freezes.
EIF3_CORE = (
    "EIF3A", "EIF3B", "EIF3C", "EIF3D", "EIF3E", "EIF3F", "EIF3G", "EIF3H",
    "EIF3I", "EIF3K", "EIF3L", "EIF3M",
)


def _bound(a, b, kd):
    """One 1:1 complex, with the two finite pools in HeLa U."""
    scale = sqrt((a - b) ** 2 + kd * (2 * (a + b) + kd))
    return 2 * a * b / (a + b + kd + scale)


def _phosphorylated(total, write, erase, write_km, erase_km):
    """Steady partition with independent saturating write and erase rates."""
    if write <= 0.0:
        return 0.0
    if erase <= 0.0:
        return total
    a = write - erase
    b = erase * (write_km + total) - write * (total - erase_km)
    c = write * total * erase_km
    discriminant = max(0.0, b * b + 4 * a * c)
    root = sqrt(discriminant)
    mark = 2 * c / (b + root) if b >= 0.0 else (root - b) / (2 * a)
    return min(total, max(0.0, mark))


def _throughput(live, reference):
    """Serial reference-normalized waits, equal at the HeLa reference."""
    if any(stage <= 0.0 for stage in live):
        return 0.0
    return len(live) / sum(ref / available for ref, available in zip(reference, live, strict=True))


@dataclass(frozen=True)
class Capacity:
    loading: float
    elongation: float
    readouts: dict[str, float]
    atp_to_adp_u_h: float = 0.0


@dataclass(frozen=True)
class Factors:
    reference_u: Mapping[str, float]
    # EEF1D P29692 pools isoforms. The exchange unit uses cytosolic
    # short EEF1D (l06_eef1b). Assume half of total chains are short.
    eef1d_short_fraction: float = 0.5
    reference_atp_mM: float = 1.0
    reference_adp_mM: float = 0.1
    reference_amp_mM: float = 0.01
    # Native l05_4ebp1 and eIF4E competition. Assume 25% of BP1/2 is
    # binding-competent at the reference and a 0.03 µM apparent binding
    # scale. mTOR phosphorylation replaces the constant in the live cell.
    cap_repressor_fraction: float = 0.25
    cap_repressor_kd_u: float = 0.03
    # l10_eef2k: intact eEF2 apparent Km 1.2 µM, PMID 11015200.
    # MgATP midpoint 0.04 mM borrowed from biochemical peptide assay
    # (PMC4156036). Use assumed effective 120/h writing and 70/h
    # PPM1A rates with 1 µM eraser midpoint from l05_eef2_recovery.
    # The writer's CaM/phosphorylation permissiveness is a replaceable
    # 70% reference fraction, modulated by shared CaM in the running cell.
    eef2_km_u: float = 1.2
    eef2p_km_u: float = 1.0
    eef2k_atp_km_mM: float = 0.04
    eef2k_write_h: float = 120.0
    ppm1a_erase_h: float = 70.0
    eef2k_cam_fraction: float = 0.70
    # l05_ampk_eef2k models a 50% maximal increase in EEF2K turnover.
    # AMPK→EEF2K activation is supported by PMID 14709557 and
    # doi:10.1016/j.cellsig.2017.05.010. The latter implicates sites
    # distinct from Ser398. Pool the activation here and assume no
    # explicit second kinase phosphorylation stock or ATP demand.
    ampk_eef2k_boost: float = 0.5
    ampk_eef2k_half_u: float = 0.04
    _loading_ref: tuple = field(init=False, repr=False)
    _elongation_ref: tuple = field(init=False, repr=False)

    def __post_init__(self):
        reference = {gene: float(self.reference_u[gene]) for gene, _ in GENES}
        if any(not isfinite(v) or v <= 0 for v in reference.values()):
            raise ValueError("Positive reference amounts in U are required")
        if not isfinite(self.eef1d_short_fraction) or not 0 < self.eef1d_short_fraction <= 1:
            raise ValueError("The assumed EEF1D short fraction must be in (0, 1]")
        object.__setattr__(self, "reference_u", MappingProxyType(reference))
        loading, elongation, _, _ = self._capacities(
            reference, self.reference_atp_mM, self.reference_adp_mM, self.reference_amp_mM
        )
        if min(*loading, *elongation) <= 0.0:
            raise ValueError("The reference requires available factors at every translation stage")
        object.__setattr__(self, "_loading_ref", loading)
        object.__setattr__(self, "_elongation_ref", elongation)

    def _energy_brake(self, c, atp, adp, amp, cam):
        # Each AMPK trimer uses one alpha, beta and gamma. Include both
        # matched and expressed γ classes and proportionally share the
        # summed alpha and beta reserves. γ3 has no frozen HeLa chain
        # match. l10_ampk and PMC4700476 motivate competition by ATP.
        # At 0.2 mM ATP, take AMP half-points 0.015/0.016 mM for
        # γ1/γ2, and maximal gains 3.9x/7.8x, from HEK293 complexes.
        # The slope towards ~0.14 mM AMP at 5 mM ATP borrows the
        # mammalian titration in doi:10.1016/j.cmet.2013.08.019.
        gamma1, gamma2 = c["PRKAG1"], c["PRKAG2"]
        gamma = gamma1 + gamma2
        ampk = min(c["PRKAA1"] + c["PRKAA2"], c["PRKAB1"] + c["PRKAB2"], gamma)
        excess_atp = max(0.0, atp - 0.2)
        half1, half2 = 0.015 + 0.026 * excess_atp, 0.016 + 0.026 * excess_atp
        signal1 = 1.0 + 2.9 * amp / (amp + half1)
        signal2 = 1.0 + 6.8 * amp / (amp + half2)
        allosteric = (gamma1 * signal1 + gamma2 * signal2) / gamma if gamma else 1.0
        # Rapid balance for the activated Thr172 fraction. AMP/ADP
        # protect from PP2C dephosphorylation (PMC11088877). Weight AMP
        # tenfold above ADP as in PMID 24093679. The
        # PPM1B path is the effective AMPK phosphatase. Assume 0.2/h
        # basal upstream activation, 1/h reference phosphatase, and
        # 0.025 mM protection half-point shifted by ATP competition.
        # Upstream LKB1/CaMKK activity is buffered in the activation rate.
        protection_km = 0.025 + 0.10 * atp
        unprotected = protection_km / (protection_km + amp + 0.1 * adp)
        deactivation_h = unprotected * c["PPM1B"] / self.reference_u["PPM1B"]
        ampk_active = ampk * 0.2 / (0.2 + deactivation_h)
        signal = ampk_active * allosteric
        kinase = (c["EEF2K"] * (self.eef2k_cam_fraction if cam is None else cam)
                  * (1.0 + self.ampk_eef2k_boost * signal / (self.ampk_eef2k_half_u + signal)))
        write = self.eef2k_write_h * kinase * atp / (self.eef2k_atp_km_mM + atp)
        # PPM1A (PP2C α) reactivates Thr56 eEF2 in vitro
        # (PMID 8386634, DEPOD Thr57 with initiator Met retained).
        erase = self.ppm1a_erase_h * c["PPM1A"]
        total = c["EEF2"]
        mark = _phosphorylated(total, write, erase, self.eef2_km_u, self.eef2p_km_u)
        ready = total - mark
        atp_h = write * ready / (self.eef2_km_u + ready)
        return ready, mark, ampk, ampk_active, signal, kinase, atp_h

    def _capacities(self, c, atp, adp, amp, *, repressor=None, cam=None):
        ref = self.reference_u
        # Native bl_initiation_factors and l04_eif4f: one cap 4E,
        # one of 4G1/4G3 and one of 4A1/4A2 per effective set.
        # HeLa cap-affinity data PMID 9418880 support alternative 4G.
        if repressor is None:
            repressor = self.cap_repressor_fraction * (c["EIF4EBP1"] + c["EIF4EBP2"])
        inhibited = _bound(c["EIF4E"], repressor, self.cap_repressor_kd_u)
        cap = min(c["EIF4E"] - inhibited, c["EIF4G1"] + c["EIF4G3"],
                  c["EIF4A1"] + c["EIF4A2"])
        # Accessory helicase aids saturate at their reference scale.
        aid = c["EIF4B"] + c["EIF4H"]
        aid_ref = ref["EIF4B"] + ref["EIF4H"]
        scan = cap * (0.5 + aid / (aid_ref + aid))

        # Human eIF3 core (PMC4135593) and donor l06_eif3c. Exchangeable
        # j aids recruitment (l05_eif3j, PMID 17588516) with a moderate
        # reference-centered enhancement, leaving the direct route.
        eif3 = min(c[g] for g in EIF3_CORE)
        eif3j_factor = 0.75 + 0.5 * c["EIF3J"] / (ref["EIF3J"] + c["EIF3J"])
        # Native l06_eif2s3/l05_eif2b2. Recycling and ternary
        # recruitment use separate factors. eIF2B has two of each
        # subunit per decamer (mammalian MS, PMID 24532666).
        eif2 = min(c[g] for g in ("EIF2S1", "EIF2S2", "EIF2S3"))
        eif2b = min(c[f"EIF2B{i}"] / 2 for i in range(1, 6))
        preinit = min(eif3, eif2, c["EIF1"], c["EIF1AX"], c["EIF5"]) * eif3j_factor
        # eIF5B promotes subunit joining (human joining structures
        # doi:10.1038/s41586-022-04858-z). tRNA-Met stays with its
        # existing owner. Each joining cycle reuses eIF5B.
        joining = c["EIF5B"]

        # Native bl_eef1b_sources/l06_eef1b: one EEF1B2, one short
        # EEF1D and one EEF1G per exchange unit, three per assembled
        # complex (R-HSA-156910, PMID 35971611). Report reusable units.
        eef1a = c["EEF1A1"] + c["EEF1A2"]
        eef1b = min(c["EEF1B2"], c["EEF1D"] * self.eef1d_short_fraction, c["EEF1G"])
        eef2, mark, ampk, ampk_active, signal, kinase, atp_h = self._energy_brake(c, atp, adp, amp, cam)

        # l10_dhps and l06_dohh motivate hypusination. Use an effective
        # capacity ratio for the two steps (DHPS tetramer and DOHH
        # monomer); spermidine, NAD and O2 are buffered. As in l06_eif5a,
        # the resulting per-passage aid is optional. At whole-program
        # scale assume a ±15% range to absorb the unknown susceptible
        # sequence fraction instead of imposing a second obligatory step.
        hypusine = min(c["DHPS"] / 4, c["DOHH"])
        hypusine_ref = min(ref["DHPS"] / 4, ref["DOHH"])
        hypusinated = c["EIF5A"] * hypusine / (hypusine + 0.1 * hypusine_ref)
        eif5a_factor = 0.85 + 0.30 * hypusinated / (ref["EIF5A"] / 1.1 + hypusinated)
        loading = (scan, preinit, eif2b, joining)
        elongation = (eef1a, eef1b, eef2)
        reads = {
            "eif4f_u": cap, "eif4e_repressed_u": inhibited, "scanning_u": scan,
            "eif3_u": eif3, "eif3j_recruitment_factor": eif3j_factor,
            "eif2_u": eif2, "eif2b_decamer_u": eif2b, "preinit_u": preinit,
            "eif5b_joining_u": joining, "eif5a_hypusinated_u": hypusinated,
            "eif5a_passage_factor": eif5a_factor,
            "eef1a_u": eef1a, "eef1b_unit_u": eef1b,
            "eef2_u": eef2, "eef2_t56p_u": mark,
            "ampk_trimer_u": ampk, "ampk_active_trimer_u": ampk_active,
            "ampk_eef2k_signal_u": signal, "eef2k_effective_u": kinase,
            "eef2k_atp_to_adp_u_h": atp_h,
        }
        return loading, elongation, reads, atp_h

    def availability(self, active_u: Mapping[str, float], *, atp_mM=None, adp_mM=None, amp_mM=None,
                     repressor_u=None, cam_fraction=None):
        """Relative starts and elongation at live delivered factor amounts."""
        live = {gene: float(active_u[gene]) for gene, _ in GENES}
        adenylates = (
            self.reference_atp_mM if atp_mM is None else atp_mM,
            self.reference_adp_mM if adp_mM is None else adp_mM,
            self.reference_amp_mM if amp_mM is None else amp_mM,
        )
        if any(not isfinite(v) for v in (*live.values(), *adenylates)):
            raise ValueError("Finite factor amounts and adenylates are required")
        live = {gene: max(0.0, value) for gene, value in live.items()}
        loading, elongation, reads, atp_h = self._capacities(
            live, *(max(0.0, concentration) for concentration in adenylates),
            repressor=repressor_u, cam=cam_fraction,
        )
        return Capacity(_throughput(loading, self._loading_ref),
                        _throughput(elongation, self._elongation_ref) * reads["eif5a_passage_factor"],
                        reads, atp_h)
