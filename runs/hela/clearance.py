"""Conditional decapping and RNA-body recycling after template inactivation.

MessageProgram owns every loss of a usable template. This module changes
its intrinsic decay multiplier and follows the fraction entering a
DCP2-dependent route after that loss. The other route remains in the
existing effective decay boundary. Neither route removes a template twice.

The conditional target list and route shares come from
runs.decapping_targets and runs.message_clearance, based on Luo et al.
doi:10.1021/acs.biochem.0c00069 Table S2. Stabilization is association
evidence, not proof of direct recognition. The 0.25 and 0.5 shares are
assumptions at reference free enzyme, not measured probabilities. All
matched targets compete for the same DCP2 and XRN1 pools. EDC4 scaffolds
DCP2 and XRN1 in human cells (PMC4005699, doi:10.1038/nsmb.2413).
A 1:1 DCP2–EDC4 capacity is a rapid-assembly proxy. DCP1 and other
recognition cofactors and unmatched clients remain buffered.

States count molecules/cell and rates molecules/cell/h. A committed
inactive capped queue precedes DCP2 binding and cleavage, which releases
one m7GDP and a body. XRN1 binds and digests the body, releasing ordinary
nucleotides. A reference 600 s encounter/turnover time comes from the
native illustrative model. XRN1 speeds of 38 and 46.5 nt/s are borrowed
from its human reporter interpretation (PMC6675935). These times are
adjusted upward if reference demand would otherwise exceed half of an
enzyme pool. The resulting effective rates are scenario parameters, not
new kinetic measurements. Dilution applies to every intermediate.

An input per RNA specifies its recoverable ordinary G in fmol. Cap m7GDP
is reported separately and is not credited as ordinary GMP. No new RNA
synthesis, nucleotide salvage reaction, or protein synthesis is added.
"""
from dataclasses import dataclass
import math

import numpy as np

from runs.decapping_targets import TARGETS
from .energetics import MOLECULES_PER_FMOL


MACHINERY = (("DCP2", "Q8IU60"), ("EDC4", "Q6P2E9"), ("XRN1", "Q8IZH2"))
# Representative native conditional clients with unique frozen HeLa protein
# and RNA. The second class has the native 0.5 reference route share.
CLIENTS = (("JUND", "P17535"), ("MAP3K1", "Q13233"), ("MTAP", "Q13126"),
           ("AACS", "Q86V21"), ("AK4", "P27144"), ("BAMBI", "Q13145"),
           ("MRM2", "Q9UI43"))
GENES = (*MACHINERY, *CLIENTS)
STAGES = ("inactive_capped", "dcp2_bound", "decapped_body", "xrn1_bound")
ENCOUNTER_H = 6.0


@dataclass(frozen=True)
class Occupancy:
    free_dcp2: float  # molecules/cell of the scaffolded capacity
    free_xrn1: float
    total_dcp2: float
    total_xrn1: float


@dataclass(frozen=True)
class ClearanceFlux:
    dstate_h: np.ndarray
    gmp_fmol_h: float
    diverted_g_fmol_h: float
    readouts: dict


class Clearance:
    """One batched post-inactivation route for the explicit native clients."""

    stages = STAGES

    def __init__(self, program, *, g_fmol_per_rna, reference_u=None):
        self.program = program
        self.indices = np.array([i for i, g in enumerate(program.names) if g in TARGETS],
                                dtype=np.intp)
        self.names = tuple(program.names[i] for i in self.indices)
        self.size = len(STAGES) * len(self.indices)
        rows = [TARGETS[g] for g in self.names]
        self.share = np.array([row[2] for row in rows], dtype=float)
        self.native_kx = np.array([3600 * row[3] / row[1] for row in rows], dtype=float)
        g = np.asarray(g_fmol_per_rna, dtype=float)
        if g.shape != (len(program.names),) or np.any(g < 0) or not np.all(np.isfinite(g)):
            raise ValueError("Require ordinary G in fmol per RNA for every program cohort")
        self.g = g[self.indices].copy()
        if reference_u is None:
            reference_u = {
                gene: program.chains[program.names.index(gene)] / program.c.copies_per_u
                for gene, _ in MACHINERY
            }
        self.copies_per_u = float(program.c.copies_per_u)
        d, e, x = (float(reference_u[gene]) * self.copies_per_u for gene, _ in MACHINERY)
        if not all(math.isfinite(v) and v > 0 for v in (d, e, x)):
            raise ValueError("Positive reference decapping machinery required")
        self.ref_dcp2 = min(d, e)
        self.ref_xrn1 = x
        growth = float(program.c.growth)
        capture = program.templates[self.indices] * program.rna_loss[self.indices] * self.share
        # Solve the steady transit chain backwards. Ensure the effective
        # catalytic residence times permit a nonnegative free enzyme pool.
        self.kdec = max(ENCOUNTER_H, 2 * float(capture.sum()) / self.ref_dcp2)
        queue = capture / (ENCOUNTER_H + growth)
        bound = ENCOUNTER_H * queue / (self.kdec + growth)
        decap = self.kdec * bound
        body = decap / (ENCOUNTER_H + growth)
        raw_xbound = ENCOUNTER_H * body / (self.native_kx + growth)
        scale = max(1.0, 2 * float(raw_xbound.sum()) / self.ref_xrn1)
        self.kx = self.native_kx * scale
        xbound = ENCOUNTER_H * body / (self.kx + growth)
        self.ref_free_dcp2 = self.ref_dcp2 - float(bound.sum())
        self.ref_free_xrn1 = self.ref_xrn1 - float(xbound.sum())
        self._initial = np.array([queue, bound, body, xbound]).ravel()

    def initial(self):
        return self._initial.copy()

    def occupancy(self, state, active_u):
        """Free shared enzyme counts. Pass this result to freeze coupling."""
        _, bound, _, xbound = np.maximum(0.0, np.asarray(state)).reshape(4, -1)
        total_d = max(0.0, min(active_u["DCP2"], active_u["EDC4"])) * self.copies_per_u
        total_x = max(0.0, active_u["XRN1"]) * self.copies_per_u
        return Occupancy(max(0.0, total_d - float(bound.sum())),
                         max(0.0, total_x - float(xbound.sum())), total_d, total_x)

    def decay(self, state, active_u, *, occupancy=None):
        """Multiplier for MessageProgram.rates, in program.names order."""
        occ = self.occupancy(state, active_u) if occupancy is None else occupancy
        ratio = occ.free_dcp2 / self.ref_free_dcp2
        result = np.ones(len(self.program.names))
        result[self.indices] = 1.0 - self.share + self.share * ratio
        return result

    def flux(self, state, *, degradation_h, active_u, growth_h, occupancy=None):
        """Route the actual template loss and return delayed G recovery."""
        occ = self.occupancy(state, active_u) if occupancy is None else occupancy
        queue, bound, body, xbound = np.maximum(0.0, np.asarray(state)).reshape(4, -1)
        ratio = occ.free_dcp2 / self.ref_free_dcp2
        share_live = self.share * ratio / (1 - self.share + self.share * ratio)
        incoming = np.maximum(0.0, np.asarray(degradation_h)[self.indices]) * share_live
        # If enzyme abundance falls faster than bound clients are processed,
        # release the excess clients to their preceding state.
        d_available = min(1.0, occ.total_dcp2 / float(bound.sum())) if bound.sum() else 1.0
        x_available = min(1.0, occ.total_xrn1 / float(xbound.sum())) if xbound.sum() else 1.0
        bind = ENCOUNTER_H * queue * ratio
        release_d = ENCOUNTER_H * bound * (1 - d_available)
        decap = self.kdec * bound * d_available
        engage = ENCOUNTER_H * body * occ.free_xrn1 / self.ref_free_xrn1
        release_x = ENCOUNTER_H * xbound * (1 - x_available)
        digest = self.kx * xbound * x_available
        derivatives = np.array([
            incoming - bind + release_d,
            bind - decap - release_d,
            decap - engage + release_x,
            engage - digest - release_x,
        ]) - growth_h * np.array([queue, bound, body, xbound])
        diverted = float(incoming @ self.g)
        recovered = float(digest @ self.g)
        residual = (float(derivatives.sum())
                    - (float(incoming.sum() - digest.sum())
                       - growth_h * float(queue.sum() + bound.sum() + body.sum() + xbound.sum())))
        return ClearanceFlux(derivatives.ravel(), recovered, diverted, {
            "dcp2_free_copies": occ.free_dcp2,
            "xrn1_free_copies": occ.free_xrn1,
            "dcp2_bound_copies": float(bound.sum()),
            "xrn1_bound_copies": float(xbound.sum()),
            "conditional_inactivation_copies_h": float(incoming.sum()),
            "m7gdp_fmol_h": float(decap.sum()) / MOLECULES_PER_FMOL,
            "body_digest_copies_h": float(digest.sum()),
            "gmp_fmol_h": recovered,
            "diverted_g_fmol_h": diverted,
            "intermediate_balance_copies_h": residual,
        })
