"""Separate a transferred time convention from the borrowed elongation speed."""

from ..measures import write
from .simulations import (
    BLOCK_H,
    CONTROL,
    DIRECT,
    GENES,
    SPAN,
    Variant,
    interrupt,
    sample_grid,
)
from .summarize import at, project, recovery_summary

# Factor-of-two perturbations of the illustrative 10 min per T. The
# 3.5 kb/min alternative comes from the aggregate HeLa result in Fuchs
# et al. (2014), doi:10.1186/gb-2014-15-5-r69. Neither gene was measured
# there. The full one-stage elongation sensitivity is in rna_timing.py.
MINUTES_PER_T = (5, 10, 20)
VELOCITIES = (1.5, 3.5)


def cases():
    yield DIRECT
    yield SPAN
    for minutes in MINUTES_PER_T:
        k = 60 / minutes
        for speed in VELOCITIES:
            for combine in (False, True):
                name = ("both" if combine else "rna") + f"_{minutes}min_{speed:g}kb"
                yield Variant(
                    name,
                    k if combine else None,
                    rna="processed",
                    velocity_kb_min=speed,
                    processing_h=k,
                )
    # Match span only by making the remaining waits very short.
    yield Variant("rna_fast", rna="processed", processing_h=600)


def clocks(out, rtol, refinement):
    results = []
    direct = {}
    for v in cases():
        pulse = v.pulse().integrate(sample_grid(16, refinement), CONTROL, rtol=rtol)
        x = project(pulse)
        cell = v.pulse(before_dose=True)
        reference = interrupt(cell, rtol=rtol, refinement=refinement)
        sham = project(reference.after["sham"], BLOCK_H)
        process = cell.config.qtrt_rna
        waits = v.rna == "processed"
        for j, gene in enumerate(GENES):
            split = interrupt(cell, "transcription", gene, rtol=rtol, refinement=refinement)
            hold, resume = (project(split.after[a], BLOCK_H) for a in ("hold", "resume"))
            summary = recovery_summary(v.name, "transcription", gene, sham, hold, resume)
            if v == DIRECT:
                direct[gene] = summary
                baseline = at(x, 4)["fraction_Asn"]
            values = dict(
                variant=v.name,
                gene=gene,
                mode=v.rna or "direct",
                minutes_per_T=60 / v.processing_h if waits else None,
                processing_h_inv=v.processing_h if waits else None,
                folding_h_inv=v.folding_h,
                velocity_kb_min=v.velocity_kb_min if v.rna else None,
                early_probability=process.early_probability[j] if waits else None,
                nuclear_copies_initial=cell.transit_stocks(cell.start)[j].sum() if v.rna else None,
                intact_Asn4=at(x, 4)["fraction_Asn"],
                intact_Asn4_change=at(x, 4)["fraction_Asn"] - baseline,
            )
            for k in (
                "mrna_arrival50_min",
                "mrna50_h",
                "completion50_min",
                "delivery50_min",
                "tgt_turn_h",
                "tgt50_h",
                "half_initial_deficit_h",
                "resume_Asn4",
                "aa16_resume_vs_hold_pct",
            ):
                values[k] = summary[k]
                values[k + "_change"] = summary[k] - direct[gene][k]
            results.append(values)
        print("clock", v.name, flush=True)
    write(out / "clock_transfer.csv", results)
