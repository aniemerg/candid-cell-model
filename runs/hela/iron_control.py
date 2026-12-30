"""Iron-dependent IRP allocation to the existing cytosolic RNA cohorts.

HeLa U denotes cytosolic µM equivalents. A message contributes one effective
site, using its actual current copies divided by copies_per_u. The protein
totals supplied here are delivered, binding-competent chain equivalents
before this allocation. There is no second protein or RNA synthesis owner.

PMID 12200453 and PMC2291536 describe high-affinity IRP binding to 5' ferritin
and 3' TFRC IREs. Ferritin initiation is inhibited by binding, and TFRC
binding protects its transcript from loss. The five TFRC IREs are represented
by one protective site. The intrinsic ferritin IRE Kd is ~20–100 pM.
The effective Kd values below are deliberately much larger. They absorb
unresolved RNA accessibility, competing IREs and the compartmental separation
of total delivered chains from the locally accessible pool. These are
replaceable cell-scale assumptions, not measured binding constants.

IRP1 switches between RNA-binding apo ACO1 and [4Fe–4S] aconitase.
PMIDs 23615448 and 23891004 support Fe-S supply and CIAO2A targeting.
The relative holo/apo odds at 0.5 µM labile Fe are assumed to be four,
consistent in scale with the predominantly holo form described in
PMC2527096. The quadratic Fe dependence and live GLRX3/CIAO2A scaling
approximate the unresolved cluster-delivery pathway. They are not a
stoichiometric Fe-S synthesis reaction. The holo fraction does not debit
labile Fe, since the cluster inventory is outside this allocation.

FBXL5-dependent ubiquitination and loss of IRP2 are described in
PMIDs 19762597 and 32126207. FBXL5 has no matched frozen protein
estimate, so a saturating fraction of IREB2 is available after an
effective iron-dependent clearance/exchange gate. Its assumed inactive
odds are 1 at 0.5 µM and grow with Fe squared. This approximates the
ratio of capture/clearance to replenishment without an additional FBXL5
stock, ubiquitin reaction or second IREB2 degradation owner. Oxygen
repletion, SCF availability and rapid exchange are assumed. The gate is
an effective availability, not a physical FBXL5-bound IRP2 amount.

Reference normalization preserves existing translation and RNA decay
rates at 0.5 U. Changes in the finite message amounts and both IRP pools
then affect the same shared occupancy solution.
"""

from dataclasses import dataclass
import math


GENES = (("ACO1", "P21399"), ("IREB2", "P48200"),
         ("CIAO2A", "Q9H5X1"), ("GLRX3", "O76003"))
TARGETS = ("FTH1", "FTL", "TFRC")
# Effective U, with different IRP2 preferences for ferritin and TFRC.
# Intrinsic affinities are much tighter, as described above.
KD1 = (0.020, 0.020, 0.080)
KD2 = (0.020, 0.020, 0.160)


def _occupancy(a, b, rna):
    """RNA occupancies, free-chain derivatives and bound-chain totals."""
    fractions = []
    bound1 = bound2 = 0.0
    j11 = j12 = j21 = j22 = 0.0
    for r, k1, k2 in zip(rna, KD1, KD2, strict=True):
        x, y = a / k1, b / k2
        den = 1.0 + x + y
        f1, f2 = x / den, y / den
        fractions.append(f1 + f2)
        bound1 += r * f1
        bound2 += r * f2
        j11 += r * (1.0 + y) / (k1 * den * den)
        j12 -= r * x / (k2 * den * den)
        j21 -= r * y / (k1 * den * den)
        j22 += r * (1.0 + x) / (k2 * den * den)
    return fractions, bound1, bound2, j11, j12, j21, j22


def _allocate(aco, irp2, holo_odds, clearance_odds, rna):
    """Solve conservation for free apo ACO1 and available IRP2.

    Each RNA site can be empty or bind either IRP. ACO1 also has a holo
    state, and IRP2 has an effective unavailable fraction. Damped Newton
    iteration respects nonnegative free amounts at every step.
    """
    ca, cb = 1.0 + holo_odds, 1.0 + clearance_odds
    a = aco / (ca + sum(r / k for r, k in zip(rna, KD1, strict=True)))
    b = irp2 / (cb + sum(r / k for r, k in zip(rna, KD2, strict=True)))
    scale = max(aco + irp2, 1e-15)
    for _ in range(24):
        f, ba, bb, j11, j12, j21, j22 = _occupancy(a, b, rna)
        e1, e2 = ca * a + ba - aco, cb * b + bb - irp2
        err = abs(e1) + abs(e2)
        if err <= 1e-12 * scale:
            break
        j11 += ca
        j22 += cb
        determinant = j11 * j22 - j12 * j21
        da = (j22 * e1 - j12 * e2) / determinant
        db = (j11 * e2 - j21 * e1) / determinant
        step = 1.0
        for _ in range(20):
            na, nb = a - step * da, b - step * db
            if na >= 0.0 and nb >= 0.0:
                _, n1, n2, *_ = _occupancy(na, nb, rna)
                if abs(ca * na + n1 - aco) + abs(cb * nb + n2 - irp2) < err:
                    a, b = na, nb
                    break
            step *= 0.5
        else:
            break
    f, ba, bb, *_ = _occupancy(a, b, rna)
    return a, b, f, ba, bb


@dataclass(frozen=True)
class IronResponse:
    loading: dict[str, float]
    decay: dict[str, float]
    aco1_holo_u: float
    aco1_apo_u: float
    readouts: dict[str, float]


class IronControl:
    def __init__(self, reference_u, reference_rna_u, *, reference_fe_u=0.5):
        if not math.isfinite(reference_fe_u) or reference_fe_u <= 0:
            raise ValueError("A positive reference labile iron amount is required")
        self.reference_fe_u = reference_fe_u
        self.ciao_ref = max(0., reference_u["CIAO2A"])
        self.glrx_ref = max(0., reference_u["GLRX3"])
        self.reference = self._response(reference_u, reference_rna_u, reference_fe_u)[0]

    def _response(self, active_u, rna_u, labile_u):
        aco = max(0., active_u["ACO1"])
        irp2 = max(0., active_u["IREB2"])
        iron = max(0., labile_u) / self.reference_fe_u
        ciao = max(0., active_u["CIAO2A"]) / self.ciao_ref if self.ciao_ref else 0.
        glrx = max(0., active_u["GLRX3"]) / self.glrx_ref if self.glrx_ref else 0.
        holo_odds = 4.0 * iron * iron * ciao * glrx
        clearance_odds = iron * iron
        rna = tuple(max(0., rna_u[g]) for g in TARGETS)
        a, b, occupied, ba, bb = _allocate(aco, irp2, holo_odds, clearance_odds, rna)
        return occupied, {
            "aco1_holo": a * holo_odds,
            "aco1_apo": a + ba,
            "irp2_free": b,
            "irp2_unavailable": b * clearance_odds,
            "irp2_bound": bb,
            "aco1_free": a,
        }

    def response(self, *, active_u, rna_u, labile_u):
        """Return normalized loading and decay controls for the shared RNA owner."""
        occupied, forms = self._response(active_u, rna_u, labile_u)
        # 2% residual initiation allows partial competition with initiation
        # factors. TFRC protection is incomplete even when its site is bound.
        loading = {
            g: (1.0 - 0.98 * occupied[i]) / (1.0 - 0.98 * self.reference[i])
            for i, g in enumerate(TARGETS[:2])
        }
        decay = {"TFRC": (1.0 - 0.90 * occupied[2]) / (1.0 - 0.90 * self.reference[2])}
        reads = {f"iron_control_{k}_u": v for k, v in forms.items()}
        reads.update({f"iron_control_{g}_occupied": p for g, p in zip(TARGETS, occupied, strict=True)})
        reads["iron_control_aco1_balance_u"] = (
            forms["aco1_holo"] + forms["aco1_apo"] - max(0., active_u["ACO1"]))
        return IronResponse(loading, decay, forms["aco1_holo"], forms["aco1_apo"], reads)
