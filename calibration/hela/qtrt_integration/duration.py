"""How much of the result depends on waiting one reference protein lifetime?

Keep the cell, chemistry and initial abundance fixed. Compare the two
isolated changes at shorter and longer interruptions. No assay here
measures recovery. All times are simulated from the common inoculum.
"""

import numpy as np
from scipy.integrate import trapezoid

from ..measures import write
from .simulations import BLOCK_H, DIRECT, FOLD, GENES, RNA, interrupt
from .summarize import project, recovery_summary, rising, series

BLOCKS_H = (2.0, 6.0, 10.0, BLOCK_H, 32.0)


def stopping(sham, interrupted, gene, cell):
    """First time the falling series reaches a fraction of its matched sham."""
    scale = cell.context.copies_per_u
    t = series(interrupted, "time_h")
    if not np.array_equal(t, series(sham, "time_h")):
        raise ValueError("Interruption and sham need the same culture ages")

    def crossing(key, fraction):
        base = series(sham, key)
        if min(base) <= 0:
            return None
        return rising(t, fraction - series(interrupted, key) / base)

    def time_min(suffix):
        x = crossing(gene + suffix, 0.5)
        return 60 * x if x is not None else None

    # The difference of mature amounts has the same sign as the
    # difference of free amounts at common, positive accessibility,
    # because bound enzyme consumes one chain of each type.
    first = series(interrupted, "QTRT1_total_u") - series(interrupted, "immature_qtrt1_u")
    second = series(interrupted, "QTRT2_total_u")
    ready = series(interrupted, gene + "_ready_u_h") * scale
    made = series(interrupted, gene + "_chains_h")
    # A coarse trapezoid of the brief runoff spike can exceed the
    # number initially engaged. Instead integrate the charged ribosome
    # inventory, using the same exits as expression.Program.flux.
    particles = series(interrupted, gene + "_ribosomes")
    starts = series(interrupted, gene + "_starts_h")
    growth = series(interrupted, "growth_h")
    b = cell.program
    retired = trapezoid(particles * (growth + b.intrinsic[b.r]), t)
    begun = trapezoid(starts, t)
    completed = particles[0] + begun - particles[-1] - retired
    immature = (
        series(interrupted, "immature_qtrt1_u") * scale if gene == "QTRT1" else np.zeros_like(t)
    )
    lost_immature = trapezoid(immature * (growth + b.intrinsic[cell.indices[gene]]), t)
    delivered = completed + immature[0] - immature[-1] - lost_immature
    end = interrupted[-1]
    values = dict(
        fall_arrival50_min=time_min("_mrna_synthesis_h"),
        fall_mrna50_min=time_min("_mrna"),
        fall_completion50_min=time_min("_chains_h"),
        fall_delivery50_min=time_min("_ready_u_h"),
        fall_tgt01_h=crossing("tgt_u", 0.99),
        fall_tgt05_h=crossing("tgt_u", 0.95),
        fall_tgt10_h=crossing("tgt_u", 0.90),
        QTRT1_scarcer_h=rising(t, second - first),
        mature_QTRT1_minus_QTRT2=(first[-1] - second[-1]) * scale,
        prior_ribosomes=particles[0],
        prior_immature=immature[0],
        ribosomes_loaded=begun,
        ribosomes_diluted_or_lost=retired,
        immature_diluted_or_lost=lost_immature,
        chains_completed_during=completed,
        chains_delivered_during=delivered,
        completion_quadrature_difference=trapezoid(made, t) - completed,
        delivery_quadrature_difference=trapezoid(ready, t) - delivered,
        messages_arrived_during=trapezoid(series(interrupted, gene + "_mrna_synthesis_h"), t),
        free_QTRT1_at_split=end["free_qtrt1_u"] * scale,
        free_QTRT2_at_split=end["free_qtrt2_u"] * scale,
    )
    return values


def durations(out, rtol, refinement):
    outputs = []
    baseline = {}
    for v in (DIRECT, FOLD, RNA):
        cell = v.pulse(before_dose=True)
        for block in BLOCKS_H:
            solver = dict(rtol=rtol, refinement=refinement, block_h=block)
            control = interrupt(cell, **solver)
            never = project(control.before, block)
            sham = project(control.after["sham"], block)
            for gate in ("loading", "transcription"):
                if (v == FOLD and gate != "loading") or (v == RNA and gate != "transcription"):
                    continue
                for gene in GENES:
                    split = interrupt(cell, gate, gene, **solver)
                    pre = project(split.before, block)
                    h, r = (project(split.after[a], block) for a in ("hold", "resume"))
                    summary = recovery_summary(v.name, gate, gene, sham, h, r)
                    key = block, gate, gene
                    tr = series(r, "fraction_Asn") - series(h, "fraction_Asn")
                    if v == DIRECT:
                        baseline[key] = summary, tr
                    ref, ref_effect = baseline[key]
                    effect = tr - ref_effect
                    peak = int(np.argmax(abs(effect)))
                    stats = {}
                    for field in (
                        "completion50_min",
                        "delivery50_min",
                        "tgt_turn_h",
                        "tgt50_h",
                        "half_initial_deficit_h",
                        "resume_Asn4",
                        "aa16_resume_vs_hold_pct",
                    ):
                        a, b = summary[field], ref[field]
                        stats[field + "_change"] = (
                            a - b if a is not None and b is not None else None
                        )
                    for name in GENES:
                        stats["min_free_" + name + "_u"] = min(
                            min(series(arm, "free_" + name.lower() + "_u"))
                            for arm in (pre, h, r, sham)
                        )
                    stats.update(
                        interaction_peak=effect[peak],
                        interaction_peak_h=r[peak]["dose_h"],
                        interaction_at4=effect[int(np.flatnonzero(series(r, "dose_h") == 4)[0])],
                        max_boundary_difference_count=max(
                            trial.continuity(arm)["unequal_coordinates"]
                            for trial in (control, split)
                            for arm in trial.after
                        ),
                    )
                    outputs.append(dict(**summary, **stopping(never, pre, gene, cell), **stats))
            print("interruption", v.name, block, "h", flush=True)
    write(out / "durations.csv", outputs)
