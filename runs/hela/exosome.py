"""Cytosolic and nuclear RNA exosome branches sharing one Exo9 core.

Cytosolic rates follow already inactive, capped RNA in the existing
clearance module, plus the native l04_dis3l ACTB and ALDH2 routes when
those cohorts are present. No full-length translating RNA or fresh NMD
substrate is created here. The caller subtracts arrivals to the native
branch from immediate nucleotide recovery. Existing-queue digestion
takes RNA from the same stock as DCP2. The caller can apply the nuclear
factor to the existing late degradation and use its existing recovery.

All particle, RNA and nucleotide-remnant states are in copies per live
cell. Delivered enzymes enter in reference HeLa U (copies_per_u). No
expression, delivery, chain-loss, cofactor supply or ATP owner is added.
"""

from dataclasses import dataclass
import math

import numpy as np

from .energetics import MOLECULES_PER_FMOL


CORE = (
    ("EXOSC1", "Q9Y3B2"), ("EXOSC2", "Q13868"), ("EXOSC3", "Q9NQT5"),
    ("EXOSC4", "Q9NPD3"), ("EXOSC5", "Q9NQT4"), ("EXOSC6", "Q5RKV6"),
    ("EXOSC7", "Q15024"), ("EXOSC8", "Q96B26"), ("EXOSC9", "Q06265"),
)
CATALYTIC = (("DIS3", "Q9Y2L1"), ("DIS3L", "Q8TF46"), ("EXOSC10", "Q01780"))
# Q15477, Q6PGP7 and Q9GZS3 are SKIV2L, TTC37 and WDR61 in frozen
# maintenance.csv.gz. The matching transcript names use current HGNC.
SKI = (("SKIC2", "Q15477"), ("SKIC3", "Q6PGP7"), ("SKIC8", "Q9GZS3"))
GENES = (*CORE, *CATALYTIC, *SKI, ("DCPS", "Q96C86"))

# HeLa-S3 whole-cell poly(A) RNA, ENCODE ENCSR000CPR, GRCh38 GENCODE V29,
# replicates ENCFF068HUH and ENCFF217SNF. NCBI Gene 6499 and Q15477 both
# map SKIC2 to ENSG00000204351. The original frozen RNA table omits it.
TEMPLATE_SOURCE = {"SKIC2": ("ENSG00000204351.11", 21.38, 33.50)}
TEMPLATE_TPM = {
    gene: (rep1 + rep2) / 2 for gene, (_, rep1, rep2) in TEMPLATE_SOURCE.items()
}

# Source rosters, CPX-476/591/592/593/600, each share every core chain 1:1.
# PMC2910271 and PMC2910272 distinguish human DIS3, predominantly
# nuclear, from cytoplasmic DIS3L. EXOSC10 is enriched in the nucleolus,
# also present elsewhere. The cytosolic dual form is a small mobile
# fraction in the donor, fixed here because its abundance is unresolved.
VARIANTS = (
    ("nuclear_dis3_exosc10", "CPX-476"),
    ("nucleolar_exosc10", "CPX-591"),
    ("cytosolic_dis3l", "CPX-592"),
    ("nuclear_dis3", "CPX-593"),
    ("cytosolic_dis3l_exosc10", "CPX-600"),
)
NATIVE_CLIENTS = ("ACTB", "ALDH2")

# The host currently approximates mean G and U each as one quarter of
# message bases. Leave one average ordinary residue in the short cap,
# then allow rapid conversion of the diphosphate remnant to usable
# monophosphate as part of the existing nucleotide-recovery boundary.
# The methylated cap guanosine itself is outside ordinary G throughout.
CAP_RESIDUE_G_FMOL = 0.25 / MOLECULES_PER_FMOL


def _bound(amount, ligand, kd):
    """1:1 rapid association with both finite partners, in the same units."""
    total = amount + ligand + kd
    discriminant = (amount - ligand) ** 2 + kd * (2.0 * (amount + ligand) + kd)
    return 2.0 * amount * ligand / (total + math.sqrt(discriminant))


@dataclass(frozen=True)
class Activity:
    nuclear_relative: float
    cytoplasmic_u: float
    ski_u: float
    dcps_u: float
    free_core_u: float
    variants_u: tuple


@dataclass(frozen=True)
class ExosomeFlux:
    dstate_h: np.ndarray
    clearance_capped_use_copies_h: np.ndarray
    diverted_g_fmol_h: float
    gmp_fmol_h: float
    atp_to_adp_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class Exosome:
    # Physical-unit scenarios. Association is a rapid equilibrium with
    # the reported molecular forms. Human cellular affinities of these
    # complete assemblies are unavailable; assume a common apparent
    # 0.05 µM association scale via cytosolic-equivalent U for both seats.
    core_kd_u: float = 0.05
    exosc10_kd_u: float = 0.05
    nucleolar_vacant_fraction: float = 0.9
    mobile_exosc10_fraction: float = 0.02
    # DIS3 is the dominant effector of protein-coding nuclear quality
    # control (PMC6403362, acute degrons in HCT116). Give the dual form
    # an assumed per-particle 25% enhancement. The EXOSC10-only nucleolar
    # form competes for core; its pre-rRNA clients stay implicit.
    nuclear_dual_efficiency: float = 1.25
    # Human DIS3L activity and metal dependence are supported by
    # PMC2910272 (267-nt RNA, 37 °C, enzyme immunoprecipitates). Use
    # 0.2 mM for a replaceable Mg activity scale, as in cofactors.py.
    # Catalytic Mg is buffered in the existing exchangeable pool.
    mg_km_mM: float = 0.2
    # l04_dis3l assigns a 25% share and half SKI-assisted to exposed
    # ACTB/ALDH2. The assistance fraction is an assumption. Access of
    # other inactive capped queues is a parallel generic decay scenario.
    native_share: float = 0.25
    conditional_access: float = 0.5
    assisted_share: float = 0.5
    # Assume a five-minute effective residence per RNA at saturation
    # and 0.018 µM exposed ends. These absorb encounter, threading and
    # sequence/length differences and are not DIS3L chemical kinetics.
    digest_h: float = 12.0
    ends_km_u: float = 0.018
    # Mammalian SKI is 1:1:2 and channels stalled ribosome RNA to DIS3L
    # (doi:10.1038/s41586-024-08015-6; PMID 35120588). Assume 20 nM SKI
    # and 0.2 mM ATP opening scales and 12 presentations/SKI/h. Debit a
    # minimal one ATP per realized opening, as in l04_dis3l, with the
    # additional ATP needed for full unwinding/processing still implicit.
    ski_km_u: float = 0.02
    ski_atp_km_mM: float = 0.2
    ski_present_h: float = 12.0
    # DcpS has one productive site per asymmetric dimer (PMID 15068804).
    # Borrow ~0.1/s under excess substrate for purified human enzyme at
    # 25 °C (PMC2423256, Fig 2B s^-1). Apparent 0.2 µM cap scale, 25% of
    # dimers accessible in cytosol and rapid dimer formation are assumed.
    dcps_h: float = 360.0
    cap_km_u: float = 0.2
    dcps_cytoplasmic_fraction: float = 0.25

    def program(self, names, clearance_names, g_fmol_per_rna, reference_active_u, *,
                copies_per_u, reference_mg_mM=0.7):
        return Program(self, names, clearance_names, g_fmol_per_rna,
                       reference_active_u, copies_per_u, reference_mg_mM)


class Program:
    def __init__(self, config, names, clearance_names, g_fmol_per_rna,
                 reference_active_u, copies_per_u, reference_mg_mM):
        self.config = config
        self.copies_per_u = float(copies_per_u)
        self.names = tuple(names)
        self.clearance_names = tuple(clearance_names)
        self.native_names = tuple(
            gene for gene in NATIVE_CLIENTS if gene in names and gene not in clearance_names
        )
        self.stages = (*(f"{gene}_exosome_inactive_capped" for gene in self.native_names),
                       "exosome_short_cap")
        self.native_idx = np.array([self.names.index(g) for g in self.native_names], dtype=int)
        self.size = len(self.stages)
        self.n_native = len(self.native_names)
        self.n_clearance = len(self.clearance_names)
        indices = [self.names.index(g) for g in (*self.native_names, *self.clearance_names)]
        g_fmol = np.asarray(g_fmol_per_rna, dtype=float)[indices]
        if np.any(g_fmol < CAP_RESIDUE_G_FMOL):
            raise ValueError("Exosome cohorts require G equivalents for at least one cap residue")
        self.body_g = g_fmol - CAP_RESIDUE_G_FMOL
        self.native_g = g_fmol[:self.n_native]
        self.clearance_g = g_fmol[self.n_native:]
        self.access = np.repeat([1.0, config.conditional_access], [self.n_native, self.n_clearance])
        self.ends_km_copies = config.ends_km_u * self.copies_per_u
        self.cap_km_copies = config.cap_km_u * self.copies_per_u
        self.reference_nuclear_u, self.reference_cytoplasmic_u, *_ = self._assembly(
            reference_active_u, reference_mg_mM
        )
        if min(self.reference_nuclear_u, self.reference_cytoplasmic_u) <= 0.0:
            raise ValueError("Positive HeLa reference nuclear and cytosolic exosome required")
        self.reference = self.activity(reference_active_u, free_mg_mM=reference_mg_mM)

    def _assembly(self, active_u, free_mg_mM):
        c = self.config
        core = min(max(0.0, active_u[g]) for g, _ in CORE)
        dis3, dis3l, exosc10 = (max(0.0, active_u[g]) for g, _ in CATALYTIC)
        # DIS3 and DIS3L compete for the same structural site. Equal
        # apparent affinities let a single 1:1 solution use their sum,
        # partitioned by delivery; each variant occupies one shared core.
        dis_sites = _bound(core, dis3 + dis3l, c.core_kd_u)
        cytosolic = dis_sites * dis3l / (dis3 + dis3l) if dis_sites else 0.0
        nuclear = dis_sites - cytosolic
        nucleolar_empty = c.nucleolar_vacant_fraction * (core - dis_sites)
        # Each of the nuclear and mobile EXOSC10 partitions uses a
        # separate rapid association. A bound EXOSC10 can occupy a core
        # with DIS3 on the other site, or a nucleolar core with no DIS3.
        mobile_exosc10 = c.mobile_exosc10_fraction * exosc10
        nuc_plus_nol = nuclear + nucleolar_empty
        exosc10_nuclear = _bound(nuc_plus_nol, exosc10 - mobile_exosc10, c.exosc10_kd_u)
        nuclear_dual = exosc10_nuclear * nuclear / nuc_plus_nol if nuc_plus_nol else 0.0
        nucleolar = exosc10_nuclear - nuclear_dual
        cytosolic_dual = _bound(cytosolic, mobile_exosc10, c.exosc10_kd_u)
        nuclear_only = nuclear - nuclear_dual
        variants = (nuclear_dual, nucleolar, cytosolic - cytosolic_dual, nuclear_only,
                    cytosolic_dual)
        mg = max(0.0, free_mg_mM)
        catalysis = mg / (c.mg_km_mM + mg)
        return ((nuclear_only + c.nuclear_dual_efficiency * nuclear_dual) * catalysis,
                cytosolic * catalysis, core - dis_sites - nucleolar, variants)

    def activity(self, active_u, *, free_mg_mM):
        nuclear, cytoplasmic, free_core, variants = self._assembly(active_u, free_mg_mM)
        ski2, ski3, ski8 = (max(0.0, active_u[g]) for g, _ in SKI)
        ski = min(ski2, ski3, ski8 / 2.0)
        dcps = max(0.0, active_u["DCPS"]) * self.config.dcps_cytoplasmic_fraction / 2.0
        return Activity(nuclear / self.reference_nuclear_u, cytoplasmic, ski, dcps,
                        free_core, variants)

    def _native_incoming(self, active, degradation_h):
        ratio = active.cytoplasmic_u / self.reference_cytoplasmic_u
        share = min(1.0, self.config.native_share * ratio)
        return share * np.maximum(0.0, np.asarray(degradation_h)[self.native_idx])

    def _digest(self, queue, active, atp_mM):
        c = self.config
        weighted = self.access * queue
        substrate = float(weighted.sum())
        capacity = c.digest_h * active.cytoplasmic_u * self.copies_per_u
        per_end = capacity / (self.ends_km_copies + substrate)
        ski_capture = active.ski_u / (c.ski_km_u + active.ski_u)
        atp = max(0.0, atp_mM)
        direct = (1.0 - c.assisted_share) * per_end
        assisted = c.assisted_share * per_end * ski_capture * atp / (c.ski_atp_km_mM + atp)
        ski_capacity = c.ski_present_h * active.ski_u * self.copies_per_u
        if substrate * assisted > ski_capacity:
            assisted = ski_capacity / substrate
        return (direct + assisted) * weighted, substrate * assisted

    def initial(self, growth_h, degradation_h=None, *, clearance_queued_copies=None, atp_mM=2.0):
        """Start empty or equilibrate with optional fixed reference arrivals."""
        state = np.zeros(self.size)
        if degradation_h is None:
            return state
        queued = (np.zeros(self.n_clearance) if clearance_queued_copies is None
                  else np.maximum(0.0, np.asarray(clearance_queued_copies)))
        incoming = self._native_incoming(self.reference, degradation_h)
        demand = float(incoming.sum())
        if demand and growth_h > 0.0:
            # All native cohorts have equal access per inactive RNA,
            # so their steady composition equals the arrivals' shares.
            fraction = incoming / demand
            lo, hi = 0.0, demand / growth_h
            for _ in range(40):
                mid = (lo + hi) / 2.0
                rate, _ = self._digest(np.concatenate((mid * fraction, queued)),
                                       self.reference, atp_mM)
                if rate[:self.n_native].sum() + growth_h * mid < demand:
                    lo = mid
                else:
                    hi = mid
            state[:-1] = (lo + hi) / 2.0 * fraction
        all_queued = np.concatenate((state[:-1], queued))
        cap_source = float(self._digest(all_queued, self.reference, atp_mM)[0].sum())
        if cap_source:
            v = self.config.dcps_h * self.reference.dcps_u * self.copies_per_u
            k = self.cap_km_copies
            b = v + growth_h * k - cap_source
            root = math.sqrt(b * b + 4.0 * growth_h * k * cap_source)
            if b > 0.0:
                state[-1] = 2.0 * k * cap_source / (b + root)
            elif growth_h > 0.0:
                state[-1] = (root - b) / (2.0 * growth_h)
        return state

    def flux(self, state, *, active, clearance_queued_copies, degradation_h, atp_mM, growth_h):
        state = np.maximum(0.0, np.asarray(state))
        caps = float(state[-1])
        queue = np.concatenate((state[:-1], np.maximum(0.0, clearance_queued_copies)))
        incoming = self._native_incoming(active, degradation_h)
        digest, ski_h = self._digest(queue, active, atp_mM)
        cap_source = float(digest.sum())
        cap_use = (self.config.dcps_h * active.dcps_u * self.copies_per_u
                   * caps / (self.cap_km_copies + caps))
        out = -growth_h * state
        out[:-1] += incoming - digest[:self.n_native]
        out[-1] += cap_source - cap_use
        diverted = float(incoming @ self.native_g)
        recovery = float(digest @ self.body_g) + CAP_RESIDUE_G_FMOL * cap_use
        decapping_use = digest[self.n_native:]
        cap_residual = out[-1] + growth_h * caps + cap_use - cap_source
        g_balance = (float((out[:-1] + growth_h * state[:-1]) @ self.native_g)
                     + CAP_RESIDUE_G_FMOL * (out[-1] + growth_h * caps)
                     - diverted - float(decapping_use @ self.clearance_g) + recovery)
        reads = {
            **{f"exosome_{label}_u": amount for (label, _), amount in zip(VARIANTS, active.variants_u, strict=True)},
            "exosome_free_core_u": active.free_core_u,
            "exosome_nuclear_decay_relative": active.nuclear_relative,
            "exosome_cytoplasmic_active_u": active.cytoplasmic_u,
            "exosome_ski_active_u": active.ski_u,
            "exosome_dcps_cytoplasmic_dimers_u": active.dcps_u,
            "exosome_native_diverted_copies_h": float(incoming.sum()),
            "exosome_competing_clearance_copies_h": float(decapping_use.sum()),
            "exosome_body_digest_copies_h": cap_source,
            "exosome_short_cap_copies": caps,
            "exosome_cap_balance_copies_h": cap_residual,
            "exosome_recovered_gmp_fmol_h": recovery,
            "exosome_g_balance_fmol_h": g_balance,
            "exosome_m7gmp_fmol_h": cap_use / MOLECULES_PER_FMOL,
            "exosome_ski_atp_fmol_h": ski_h / MOLECULES_PER_FMOL,
        }
        return ExosomeFlux(out, decapping_use, diverted, recovery, ski_h / MOLECULES_PER_FMOL, reads)

    def cap_diagonal_h(self, state, active, growth_h):
        """Exact short-cap loss derivative, the fast scalar in this block."""
        k = self.cap_km_copies
        v = self.config.dcps_h * active.dcps_u * self.copies_per_u
        return -growth_h - v * k / (k + max(0.0, state[-1])) ** 2
