"""One live HeLa V-ATPase capacity for endosomal recycling and Ragulator.

Reuse delivered subunits and partition one membrane sector inventory and
one cytosolic head inventory among accessible organelles. Pump activity
draws on cytosolic ATP. Endosomal acidification and the lysosomal
Ragulator signal are separate relative readouts of this assembly.
"""

import math
from dataclasses import dataclass


CARGO_ANCHORS = (
    ("ATP6V0A1", "Q93050"), ("ATP6V0A2", "Q9Y487"), ("TCIRG1", "Q13488"),
)
# Native l09_atp6ap2 reserves one COPII slot per completed V0. The
# mutually exclusive a anchors can count that cargo once. c and the
# two accessory anchors are membrane constituents of the same sector.
CARGO_GENES = (*CARGO_ANCHORS, ("ATP6V0C", "P27449"),
               ("ATP6AP1", "Q15904"), ("ATP6AP2", "O75787"))
HEAD = (
    ("ATP6V1A", "P38606", 3), ("ATP6V1B2", "P21281", 3),
    ("ATP6V1E1", "P36543", 3), ("ATP6V1G1", "O75348", 3),
    ("ATP6V1C1", "P21283", 1), ("ATP6V1D", "Q9Y5K8", 1),
    ("ATP6V1F", "Q16864", 1), ("ATP6V1H", "Q9UI12", 1),
)
RAGULATOR = (
    ("LAMTOR1", "Q6IAA8"), ("LAMTOR2", "Q9Y2Q5"), ("LAMTOR3", "Q9UHA4"),
    ("LAMTOR4", "Q0VGL1"), ("LAMTOR5", "O43504"),
)
GENES = (
    *CARGO_GENES, *((gene, accession) for gene, accession, _ in HEAD),
    ("ATP6V0D1", "P61421"), ("VMA21", "Q3ZAQ7"),
    ("DMXL1", "Q9Y485"), ("DMXL2", "Q8TDJ6"), ("WDR7", "Q9Y4E6"), ("ROGDI", "Q9GZN7"),
    *RAGULATOR,
)


@dataclass(frozen=True)
class Parameters:
    # Borrow the approximately 0.1 mM ATP scale discussed for mammalian
    # brain pump mode switching (doi:10.1038/s41586-022-05472-9).
    # Unresolved Mg competition and ADP inhibition are buffered here.
    atp_half_mM: float = 0.10
    # Purified bovine brain V-ATPase hydrolyzed ~1.4 µmol/min/mg
    # (doi:10.1038/s41467-020-17762-9), equivalent to ~19 ATP/s for an
    # 800 kDa complex. Borrow that scale with an assumed 25% pumping
    # duty at HeLa endomembranes. The effective hydrolysis cost retains
    # l10_exchange's one ATP to one ADP bookkeeping.
    hydrolysis_atp_s: float = 19.0
    pumping_duty: float = 0.25
    # Replaceable U-scale encounter parameters of the rapid partition.
    # l09_atp6v0b and l10_rave resolve the underlying delivery and
    # resupply steps as finite pulses. These are occupation scales,
    # independent of their illustrative time unit.
    vma21_half_u: float = 0.05
    mrave_half_u: float = 0.008
    sector_kd_u: float = 0.03
    assembled_without_mrave_fraction: float = 0.15
    ragulator_kd_u: float = 0.02
    # Columns give a1, a2, a3 allocation. Localization distinguishes
    # a1/a2 early/recycling routes and a3 late/lysosomal routes
    # (PMC4861423, PMC11423658), with no HeLa shares measured. The
    # residual serves other organelles and uses its share of ATP.
    endosome_anchor_fraction: tuple[float, float, float] = (0.55, 0.25, 0.15)
    lysosome_anchor_fraction: tuple[float, float, float] = (0.25, 0.05, 0.75)

    def __post_init__(self):
        if len(self.endosome_anchor_fraction) != len(CARGO_ANCHORS) or len(self.lysosome_anchor_fraction) != len(CARGO_ANCHORS):
            raise ValueError("Give one destination share per V0 anchor alternative")
        for endosome, lysosome in zip(self.endosome_anchor_fraction, self.lysosome_anchor_fraction, strict=True):
            if not (0.0 <= endosome and 0.0 <= lysosome and endosome + lysosome <= 1.0):
                raise ValueError("Each V0 anchor must be allocated at most once")
        if not 0.0 <= self.pumping_duty <= 1.0 or not 0.0 <= self.assembled_without_mrave_fraction <= 1.0:
            raise ValueError("V-ATPase duty and residual assembly must be fractions")
        if not all(math.isfinite(value) and value > 0.0 for value in
                   (self.atp_half_mM, self.vma21_half_u, self.mrave_half_u,
                    self.sector_kd_u, self.ragulator_kd_u, self.hydrolysis_atp_s)):
            raise ValueError("Require positive V-ATPase rates and occupation scales")


@dataclass(frozen=True)
class VacuolarFlux:
    acidification_relative: float
    ragulator_relative: float
    atp_to_adp_fmol_h: float
    readouts: dict[str, float]


def _sat(amount, half):
    return amount / (half + amount)


def _bound(first, second, kd):
    root = math.sqrt((first - second) ** 2 + kd * (2.0 * (first + second) + kd))
    return 2.0 * first * second / (first + second + kd + root)


class Vacuolar:
    """Algebraic occupation of delivered human V0 and V1 subunits."""

    def __init__(self, reference_u, *, cytosol_pl, reference_atp_mM, parameters=Parameters()):
        if not all(math.isfinite(value) and value > 0.0 for value in (cytosol_pl, reference_atp_mM)):
            raise ValueError("Require positive reference cytosolic volume and ATP")
        self.p = parameters
        self.fmol_per_u = cytosol_pl / 1000.0
        ref = self._capacity(reference_u)
        use = _sat(reference_atp_mM, self.p.atp_half_mM)
        self.reference_acidification_u = ref[4] * use
        self.reference_ragulator_u = ref[7] * use
        self.reference_atp_to_adp_fmol_h = self._atp_use(ref[3], use)

    def _capacity(self, active_u):
        p = self.p

        def available(gene):
            return max(0.0, float(active_u.get(gene, 0.0)))

        anchors = tuple(available(gene) for gene, _ in CARGO_ANCHORS)
        anchor_total = sum(anchors)
        v1 = min(available(gene) / copies for gene, _, copies in HEAD)
        # Human HEK293F cryo-EM (PMID 33065002): (AB2E1G1)3 C1DFH
        # and a c9 c'' d1 e1 f with ATP6AP1 and ATP6AP2. The c''
        # (ATP6V0B), e1 (ATP6V0E1) and f (RNASEK) inputs lack exact
        # frozen protein entries. Assume one available member of each
        # per supported V0 sector. Their capacities are buffered.
        v0 = min(anchor_total, available("ATP6V0C") / 9.0, available("ATP6V0D1"),
                 available("ATP6AP1"), available("ATP6AP2"))
        v0 *= _sat(available("VMA21"), p.vma21_half_u)
        # mRAVE is a reusable DMXL1-or-DMXL2/WDR7/ROGDI complex
        # (PMID 40646309). A small standing assembled share absorbs
        # pre-existing sectors under a finite-lived perturbation.
        mrave = min(available("DMXL1") + available("DMXL2"), available("WDR7"), available("ROGDI"))
        assembly = (p.assembled_without_mrave_fraction
                    + (1.0 - p.assembled_without_mrave_fraction) * _sat(mrave, p.mrave_half_u))
        holo = assembly * _bound(v0, v1, p.sector_kd_u)
        per_anchor = holo / anchor_total if anchor_total > 0.0 else 0.0
        endosome = per_anchor * sum(x * share for x, share in zip(anchors, p.endosome_anchor_fraction, strict=True))
        lysosome = per_anchor * sum(x * share for x, share in zip(anchors, p.lysosome_anchor_fraction, strict=True))
        ragulator = min(available(gene) for gene, _ in RAGULATOR)
        contact = _bound(lysosome, ragulator, p.ragulator_kd_u)
        return v0, v1, mrave, holo, endosome, lysosome, ragulator, contact

    def _atp_use(self, holo, use):
        return 3600.0 * self.p.hydrolysis_atp_s * self.p.pumping_duty * self.fmol_per_u * holo * use

    def flux(self, active_u, *, atp_mM):
        v0, v1, mrave, holo, endosome, lysosome, ragulator, contact = self._capacity(active_u)
        use = _sat(max(0.0, float(atp_mM)), self.p.atp_half_mM)
        # HeLa transferrin encounters both fast and perinuclear acidic
        # recycling compartments (PMID 15714281). Use joint pumping
        # capacity as a relative acidification service. Counterions,
        # leaks, voltage and buffering are implicit, so there is no
        # absolute pH or proton-flux claim.
        acidification = (endosome * use / self.reference_acidification_u
                         if self.reference_acidification_u > 0.0 else 0.0)
        # Zoncu et al. (PMID 22053050): local V-ATPase hydrolysis permits
        # amino-acid regulation of Ragulator independently of the net
        # proton gradient. The mTOR owner reads the lumenal nutrient
        # signal and retains intrinsic pump-free Rag exchange.
        signaling = (contact * use / self.reference_ragulator_u
                     if self.reference_ragulator_u > 0.0 else 0.0)
        atp = self._atp_use(holo, use)
        return VacuolarFlux(acidification, signaling, atp, {
            "vatpase_v0_u": v0,
            "vatpase_v1_u": v1,
            "vatpase_mrave_u": mrave,
            "vatpase_assembled_u": holo,
            "vatpase_endosomal_u": endosome,
            "vatpase_lysosomal_u": lysosome,
            "vatpase_other_u": max(0.0, holo - endosome - lysosome),
            "vatpase_ragulator_u": ragulator,
            "vatpase_ragulator_contact_u": contact,
            "vatpase_atp_occupancy": use,
            "vatpase_acidification_relative": acidification,
            "vatpase_ragulator_relative": signaling,
            "vatpase_atp_to_adp_fmol_h": atp,
        })
