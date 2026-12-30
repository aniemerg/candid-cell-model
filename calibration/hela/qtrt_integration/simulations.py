"""Matched in-cell comparisons. No Boundless import or second rate system.

All times in hours. Use the same pre-dose state on the two sides of a
restoration, including the remaining tRNA marks and the well inventory.
See protocol.md for the design. All perturbations are simulations.
"""

from dataclasses import dataclass, replace
from math import log

import numpy as np

from runs.hela.cell import Cell, CellConfig, Condition, Q, POS, Trace
from runs.hela.profile import load_profile
from runs.hela.qtrt import BOUNDLESS_FOLDING_H, QtrtDelivery
from runs.hela.qtrt_rna import GENES, PROCESSING_H, QtrtRNA
from runs.hela.salvage import Exposure
from runs.hela.shared import configure

# Zhang S2D development experiment. The starting count and well size
# follow the original shared pulse. See ../data/zhang/README.md.
DOSE = 10.0
SEED = 250_000.0
VOLUME = 2.0
# Round the longer of the two reference per-cell protein half-lives
# (20.012 h, 15.670 h). Both blocks receive the same later pulse.
BLOCK_H = 20.0
POST_H = 72.0
DEFAULT_RTOL = 2e-7
CONTROL = Condition()
OFF = tuple((g, 0.0) for g in GENES)
INTERVENTIONS = {
    "intact": CONTROL,
    "stop_loading": Condition(loading=OFF),
    "disable_catalysis": Condition(activity=OFF),
}


@dataclass(frozen=True)
class Variant:
    name: str
    folding_h: float | None = None
    start: str = "balanced"
    rna: str | None = None
    velocity_kb_min: float = 1.5
    rna_start: str = "regulated"
    processing_h: float = PROCESSING_H

    def __call__(self, cfg: CellConfig) -> CellConfig:
        """Only the indicated two delivery rules may change across arms."""
        return replace(
            cfg,
            qtrt_delivery=QtrtDelivery(self.folding_h, self.start),
            qtrt_rna=QtrtRNA(
                self.rna, self.velocity_kb_min, self.rna_start, processing_h=self.processing_h
            )
            if self.rna
            else None,
        )

    def pulse(self, *, before_dose=False, decoding="sensitive"):
        boundary = CellConfig(
            well=Exposure(
                base_nm=0.0 if before_dose else DOSE, initial_cells=SEED, medium_ml=VOLUME
            ),
            start_fractions=load_profile().starts[int(DOSE)],
        )
        cfg = self(configure(boundary))
        return Cell(replace(cfg, translation=replace(cfg.translation, decoding=decoding)))


DIRECT = Variant("direct")
FOLD = Variant("fold", BOUNDLESS_FOLDING_H)
EMPTY = Variant("empty", BOUNDLESS_FOLDING_H, "empty")
SPAN = Variant("span", rna="span")
RNA = Variant("rna", rna="processed")
BOTH = Variant("both", BOUNDLESS_FOLDING_H, rna="processed")
VARIANTS = (DIRECT, FOLD, EMPTY, SPAN, RNA, BOTH)
# Keep the initial unrestricted transcript starts for comparison.
REFERENCE_RNA = replace(RNA, name="rna_reference", rna_start="reference")
STARTS = (
    replace(SPAN, name="span_reference", rna_start="reference"),
    REFERENCE_RNA,
    replace(BOTH, name="both_reference", rna_start="reference"),
)


def reference(cell):
    """Kinetic scales per cell. The interruption is common to both genes."""
    b = cell.program
    for gene in GENES:
        i = cell.indices[gene]
        k = b.intrinsic[i]
        g = cell.context.growth
        yield dict(
            gene=gene,
            residues=b.length[i],
            chains=b.chains[i],
            engaged=b.occupied[i],
            templates=b.templates[i],
            chain_birth_h=(k + g) * b.chains[i],
            chain_intrinsic_h_inv=k,
            reference_growth_h_inv=g,
            intrinsic_half_h=log(2) / k,
            effective_half_h=log(2) / (k + g),
            mrna_intrinsic_h_inv=b.messages.loss[i],
            mrna_birth_h=b.messages.birth_h[i],
            mrna_half_h=log(2) / (b.messages.loss[i] + g),
            ribosome_transit_min=60 / b.velocity[i],
        )


def sample_grid(duration_h, refinement=1):
    """Resolve seconds of ribosome runoff, minutes of delivery and hours of pairing."""
    if refinement not in (1, 2, 4):
        raise ValueError("Use 1, 2 or 4 for the observation grid refinement")
    segments = (
        # End time in seconds and spacing in seconds.
        (120, 4),
        (600, 20),
        (3600, 60),
        (6 * 3600, 180),
        (24 * 3600, 600),
        (72 * 3600, 1200),
    )
    seconds = {0, duration_h * 3600}
    left = 0
    for end, step in segments:
        right = min(end, int(duration_h * 3600))
        seconds.update(range(left, right + 1, step // refinement))
        if right == int(duration_h * 3600):
            break
        left = right
    return np.asarray(sorted(seconds), dtype=float) / 3600


def controls(variant, decoding, rtol=DEFAULT_RTOL, *, refinement=1):
    cell = variant.pulse(decoding=decoding)
    times = sample_grid(16, refinement)
    return {name: cell.integrate(times, u, rtol=rtol) for name, u in INTERVENTIONS.items()}


@dataclass(frozen=True)
class Split:
    """One prefix and the post-dose traces grown from its final state."""

    before: Trace
    after: dict[str, Trace]

    def continuity(self, name):
        expected = self.before.states[-1].copy()
        expected[Q.start] += DOSE * self.before.cell.well.medium_ml
        actual = self.after[name].states[0]
        # Compare the entire packed vector with only the dose offset.
        # Counts of differing coordinates avoid a mixed-unit residual.
        return dict(
            unequal_coordinates=int(np.count_nonzero(actual != expected)),
            coordinates=len(actual),
            q_step_pmol=float(actual[Q.start] - self.before.states[-1, Q.start]),
        )


def recovery_solver(cell, rtol, method="BDF"):
    """Solver options for the long-dose and interruption experiments."""
    # With no respiratory reserve use, roundoff in the difference of
    # oxygen fluxes accumulates in a well counter that feeds nothing back.
    # At a 2e-11 pmol tolerance it can destabilize BDF's finite-difference
    # Jacobian in the prolonged QTRT2 hold. Keep the default 2e-10 pmol
    # floor for this counter alone. All physical stocks tighten together.
    solver = dict(rtol=rtol, method=method)
    if method == "BDF" and rtol < DEFAULT_RTOL:
        atol = np.full(cell.size, rtol * 1e-3)
        atol[POS["reserve_oxygen_pmol"]] = DEFAULT_RTOL * 1e-3
        solver["atol"] = atol
    return solver


def interrupt(
    cell, gate=None, gene=None, *, rtol=DEFAULT_RTOL, refinement=1, block_h=BLOCK_H, method="BDF"
):
    """Hold loading or transcription, split, and follow the same living culture.

    Use gate=None for the never-blocked sham. The pre-dose and post-dose
    observations at the split have the same culture age. Only the free
    base in the bath changes discontinuously. No carbon feed here.
    """
    if cell.well.input_pmol != 0:
        raise ValueError("Use an undosed culture")
    if gate is None and gene is None:
        during = CONTROL
        arms = {"sham": CONTROL}
    elif gate in ("loading", "transcription") and gene in GENES:
        during = replace(CONTROL, **{gate: ((gene, 0.0),)})
        arms = {"hold": during, "resume": CONTROL}
    else:
        raise ValueError((gate, gene))
    solver = recovery_solver(cell, rtol, method)
    before = cell.integrate(sample_grid(block_h, refinement), during, **solver)
    hours = block_h + sample_grid(POST_H, refinement)
    after = {
        arm: before.continue_with(hours, cond, add_q_nM=DOSE, **solver)
        for arm, cond in arms.items()
    }
    return Split(before, after)
