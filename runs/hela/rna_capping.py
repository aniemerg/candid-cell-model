"""Cotranscriptional cap formation coupled to the existing Pol II pause.

This is a rapid-assembly, effective release checkpoint. NuclearRNA owns every
transcript and P-TEFb already supplies the pause-release activity. A granted
release installs one m7G cap; no extra RNA or polymerase is generated. All
chain and RNA quantities here are copies per living cell. Currency output is
in fmol per living cell per hour. The caller owns the shared nucleotide and
SAM balances. Nuclear and cytosolic loss must exclude growth dilution when
reporting the cap exit.
"""

from dataclasses import dataclass
import math


# Exact HeLa frozen protein and transcript matches. CPX-891 is not a generic
# protein_pairs route because the donor also includes pause reactions. The
# canonical CBC uses NCBP1–NCBP2. NCBP1–NCBP3 is already reserved by
# protein_pairs and must be removed from active_copies before calling here.
GENES = (
    ("RNGTT", "O60942"), ("RNMT", "O43148"), ("RAMAC", "Q9BTL3"),
    ("SUPT5H", "O00267"), ("SUPT4H1", "P63272"),
    ("NCBP1", "Q09161"), ("NCBP2", "P52298"),
)


def _free(total, ligand, kd):
    """Free binding sites from a one-site equilibrium in copy units."""
    total, ligand = max(0.0, total), max(0.0, ligand)
    b = kd + ligand - total
    root = math.sqrt(b * b + 4.0 * total * kd)
    return (2.0 * total * kd / (root + b) if b >= 0.0
            else (root - b) / 2.0)


def _pair(a, b, kd):
    """Heterodimer amount, with equal free-site Kd and no double counting."""
    a, b = max(0.0, a), max(0.0, b)
    # Stable smaller root of x² - (a+b+Kd)x + ab = 0.
    s = a + b + kd
    return 2.0 * a * b / (s + math.sqrt(max(0.0, s * s - 4.0 * a * b)))


def _bound_fraction(enzyme, substrate, kd):
    free = _free(enzyme, substrate, kd)
    return free / (kd + free)


def _sat(x, half):
    x = max(0.0, x)
    return x / (half + x)


@dataclass(frozen=True)
class Permission:
    pause_scale: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class CapCosts:
    gtp_to_cap_fmol_h: float
    ppi_fmol_h: float
    rna_pi_fmol_h: float
    sam_to_sah_fmol_h: float
    atp_to_adp_fmol_h: float
    m7g_exit_fmol_h: float


@dataclass(frozen=True)
class Capping:
    reference_copies: dict[str, float]
    reference_capped_copies: float
    reference_paused_copies: float
    reference_gtp_mM: float = 0.37
    reference_atp_mM: float = 3.0
    reference_sam_mM: float = 0.050
    reference_sah_mM: float = 0.004

    def __post_init__(self):
        positive = (self.reference_paused_copies, self.reference_gtp_mM,
                    self.reference_atp_mM, self.reference_sam_mM)
        if (not all(math.isfinite(v) and v > 0 for v in positive)
                or not all(math.isfinite(v) and v >= 0 for v in
                           (self.reference_capped_copies, self.reference_sah_mM))
                or not all(math.isfinite(self.reference_copies[g])
                           and self.reference_copies[g] > 0 for g, _ in GENES)):
            raise ValueError("Capping requires positive reference machinery and pause input")

    def _sites(self, copies):
        a = lambda g: max(0.0, float(copies[g]))
        ref = self.reference_copies
        # CPX-891: one SUPT5H/SUPT4H1 per DSIF. Human RNMT–RAM
        # stimulation >5-fold in a purified assay (PMC3898117, Fig. 2C).
        # Retain 20% activity for free RNMT. Association Kd is assumed at
        # 5% of the smaller reference chain pool. Canonical CBC is one
        # NCBP1/NCBP2; the alternate NCBP1/NCBP3 pair is owned elsewhere.
        dsif = _pair(a("SUPT5H"), a("SUPT4H1"),
                     0.05 * min(ref["SUPT5H"], ref["SUPT4H1"]))
        ram = _pair(a("RNMT"), a("RAMAC"), 0.05 * min(ref["RNMT"], ref["RAMAC"]))
        rnmt = ram + 0.2 * max(0.0, a("RNMT") - ram)
        cbc = _pair(a("NCBP1"), a("NCBP2"), 0.05 * min(ref["NCBP1"], ref["NCBP2"]))
        return dsif, a("RNGTT"), rnmt, cbc

    def _fractions(self, copies, paused, capped):
        dsif, rngtt, rnmt, cbc = self._sites(copies)
        ref = self._sites(self.reference_copies)
        # Rapid one-site engagement of each serial activity. Half-binding
        # amounts are assumed at half the respective reference site counts.
        # The cap pool includes all completed nuclear intermediates, and
        # competes for the same CBC that can support pause release.
        return tuple(_bound_fraction(e, s, 0.5 * r)
                     for e, s, r in zip((dsif, rngtt, rnmt, cbc),
                                        (paused, paused, paused, capped), ref, strict=True))

    def permission(self, active_copies, *, paused_copies, capped_copies,
                   gtp_mM, atp_mM, sam_mM, sah_mM):
        """Scale the existing pause exit. Pass paired-available chain counts.

        paused_copies is the actual engaged paused RNA. capped_copies is
        the sum of all other nuclear transit stages. There is no separate
        cap state or independent synthesis. The effective cap step is
        assigned to successful pause release, so transient capped paused
        complexes and unsuccessful cap attempts are not resolved.
        """
        fractions = self._fractions(active_copies, paused_copies, capped_copies)
        reference = self._fractions(self.reference_copies, self.reference_paused_copies,
                                    self.reference_capped_copies)
        dsif, rngtt, rnmt, cbc = (v / r for v, r in zip(fractions, reference, strict=True))
        # PMC316881 shows SPT5 stimulates capping. PMC3123043 links CBC
        # to P-TEFb recruitment, and PMC3672281 describes phosphorylation
        # of DSIF/CTD/NELF during escape. CBC has a partial, assumed 30%
        # contribution to release. The existing CDK9–CCNT1 drive is retained.
        # The serial harmonic mean gives a bottleneck without counting
        # each kinase or cap enzyme as an additional transcription event.
        serial = (3.0 / (1.0 / dsif + 1.0 / rngtt + 1.0 / rnmt)
                  if min(dsif, rngtt, rnmt) > 0.0 else 0.0)
        cap_cbc = 0.7 + 0.3 * cbc
        # RNA guanylation uses GTP and RNMT uses SAM. Half-points are
        # scenario estimates. The 10/20 µM SAM/SAH scales match the
        # shared chromatin methylation approximation. ATP drives P-TEFb.
        gtp = _sat(gtp_mM, 0.080) / _sat(self.reference_gtp_mM, 0.080)
        atp = _sat(atp_mM, 0.100) / _sat(self.reference_atp_mM, 0.100)
        sam = (_sat(sam_mM, 0.010) / (1.0 + max(0.0, sah_mM) / 0.020)
               / (_sat(self.reference_sam_mM, 0.010)
                  / (1.0 + self.reference_sah_mM / 0.020)))
        scale = min(1.0, serial) * min(1.0, cap_cbc) * min(1.0, gtp) * min(1.0, atp) * min(1.0, sam)
        return Permission(scale, {"dsif_relative": dsif, "rngtt_relative": rngtt,
                                  "rnmt_relative": rnmt, "cbc_relative": cbc,
                                  "gtp_gate": gtp, "atp_gate": atp, "sam_gate": sam,
                                  "pause_scale": scale})

    @staticmethod
    def costs(released_copies_h, copies_per_fmol, *, capped_loss_copies_h=0.0):
        """Charge actual granted release and report cap loss separately.

        GTP supplies the cap guanylate and PPi. RNA triphosphatase
        releases one Pi from the nascent RNA. If the transcript ledger
        already counts PPi for its first NTP, replace that PPi with Pi.
        SAM supplies one N7 methyl.
        One ATP per release is a lower-bound effective phosphorylation
        cost, absorbing the multiple SPT5, CTD and NELF sites. The m7G
        leaving by actual RNA destruction is an explicit modified-base
        boundary. It receives no ordinary GMP salvage credit here.
        Growth dilution is not chemical cap destruction.
        """
        cap = max(0.0, released_copies_h) / copies_per_fmol
        lost = max(0.0, capped_loss_copies_h) / copies_per_fmol
        return CapCosts(cap, cap, cap, cap, cap, lost)
