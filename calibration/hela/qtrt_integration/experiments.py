"""Matched pulse, recovery and observed-data runs on the same HeLa configuration."""

from dataclasses import asdict
from pathlib import Path
import platform

import numpy as np
import scipy

from runs.hela.qtrt_rna import SPAN_NT, TERMINAL_NT
from ..measures import DATA, digest, write, write_json
from .. import qdata, singh
from . import evidence
from .attribution import separate
from .cohorts import summarize_labels
from .simulations import (
    CONTROL,
    DEFAULT_RTOL,
    BLOCK_H,
    POST_H,
    INTERVENTIONS,
    DIRECT,
    FOLD,
    BOTH,
    RNA,
    EMPTY,
    SPAN,
    VARIANTS,
    STARTS,
    GENES,
    Variant,
    controls,
    interrupt,
    reference,
    sample_grid,
)
from .summarize import (
    at,
    balances,
    capacity,
    contribution,
    pct,
    project,
    pulse_summary,
    recovery_summary,
    slim,
)


FOLD_RATES = (0.6, 1.5, 3.0, 6.0, 12.0, 24.0, 60.0, 600.0)


def parameters(out, rtol, refinement, sections):
    """Save actual input values, including the active copy scale and the source revisions."""
    from .windows import AGES, DOSE_LAGS
    from .duration import BLOCKS_H
    from .clocks import cases

    cell = DIRECT.pulse()
    stain, _ = singh.configuration("stain", 25)
    rna = RNA.pulse().config.qtrt_rna
    files = (
        "zhang/measurements.csv",
        "live_transfer/singh_2020_fig4a_vehicle.csv",
    )
    write(out / "lifetimes.csv", reference(cell))
    write_json(
        out / "parameters.json",
        dict(
            target_parent="252b86682e7f22357d6802e9add9b2e8388135f8",
            source="f714613a2f4d08c0774b0870f6f908d2ee0d08c2",
            versions=dict(
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__
            ),
            solver=dict(
                method="BDF",
                rtol=rtol,
                atol=rtol * 1e-3,
                observation_grid_factor=refinement,
                recovery_reserve_oxygen_pmol_atol=DEFAULT_RTOL * 1e-3,
            ),
            experiments=list(sections),
            pulse=asdict(cell.config),
            observation_times_h=sample_grid(16, refinement).tolist(),
            sensitivity_rates_h_inv=FOLD_RATES,
            startup_ages_h=AGES,
            dose_after_restoration_h=DOSE_LAGS,
            block_lengths_h=BLOCKS_H,
            clock_cases=[asdict(v) for v in cases()],
            observed_zhang=dict(
                doses_nM=list(map(float, qdata.DOSES)),
                times_h=list(map(float, qdata.TIMES)),
                starts_by_dose={str(k): list(v) for k, v in cell.profile.starts.items()},
                reading_halfwidth=0.0005,
            ),
            observed_singh=dict(
                endpoint_h=72,
                renewal_h=[16, 32, 48, 64],
                baseline=asdict(evidence._configured(stain, DIRECT)),
                conditions_by_glucose_mM={
                    str(g): asdict(singh.configuration("stain", g)[1]) for g in singh.LEVELS
                },
            ),
            profile=asdict(cell.profile.pulse),
            conditions={k: asdict(v) for k, v in INTERVENTIONS.items()},
            recovery=dict(
                block_h=BLOCK_H,
                post_h=POST_H,
                initial_q_nM=0,
                spike_nM=cell.well.base_nm,
                gates=("loading", "transcription"),
                genes=GENES,
                intervention_factor=0,
            ),
            copies_per_u=cell.context.copies_per_u,
            variants=[asdict(v) for v in VARIANTS],
            startup_controls=[asdict(v) for v in STARTS],
            transit=dict(
                genes=GENES,
                span_nt=SPAN_NT,
                terminal_nt=TERMINAL_NT,
                stages=rna.stages,
                rates_per_h=rna.rates_h.tolist(),
                early_probability=rna.early_probability.tolist(),
            ),
            datasets={k: digest(DATA / k) for k in files},
            sources="See sources.md, protocol.md and transfer/ for provenance and limitations.",
        ),
    )


def pulse(out: Path, rtol, refinement):
    """Full controls on both decoding laws. Isolate startup occupancy as well."""
    results, curves, budget, decomposition, balance = [], [], [], [], []
    direct, drivers = {}, []
    for v in (DIRECT, FOLD, EMPTY, SPAN, RNA, BOTH):
        for decoding in ("sensitive", "neutral"):
            runs = controls(v, decoding, rtol, refinement=refinement)
            view = {k: project(tr) for k, tr in runs.items()}
            if v == DIRECT:
                direct[decoding] = view
            for arm, tr in runs.items():
                rows = view[arm]
                ref = direct[decoding][arm]
                label = dict(variant=v.name, decoding=decoding, arm=arm)
                row = pulse_summary(rows, view["intact"], **label)
                row.update(
                    versus_direct_Asn4=row["Asn4"] - at(ref, 4)["fraction_Asn"],
                    versus_direct_Asn8=row["Asn8"] - at(ref, 8)["fraction_Asn"],
                    versus_direct_tgt16_u=row["tgt16_u"] - ref[-1]["tgt_u"],
                    versus_direct_residues_pct=pct(row["residues16"], ref[-1]["formed_residues"]),
                )
                results.append(row)
                balance.append(balances(tr, rows, **label))
                if refinement == 1:
                    curves.extend(slim(rows, **label))
                if decoding == "sensitive" and arm == "intact":
                    budget.append(capacity(tr.cell, rows, v.name))
                    decomposition.extend(contribution(tr.cell, ref, rows, v.name))
                    drivers.extend(separate(tr.cell, ref, rows, v.name))
            print("pulse", v.name, decoding, f"{view['intact'][-1]['tgt_u']:.7f} U", flush=True)
    write(out / "controls.csv", results)
    write(out / "control_balances.csv", balance)
    write(out / "capacity.csv", budget)
    write(out / "exchange_factors.csv", decomposition)
    write(out / "attribution.csv", drivers)
    if curves:
        write(out / "pulse.csv.gz", curves)


def recover(out: Path, rtol, refinement):
    comparisons, events, balances_all, curves = [], [], [], []
    ages, tags = [], []

    def collect(tr, variant, gate, target, arm, split=None):
        label = dict(variant=variant.name, gate=gate, gene=target, arm=arm)
        rows = project(tr, BLOCK_H)
        balances_all.append(balances(tr, rows, **label))
        if split is not None:
            events.append(dict(**label, **split.continuity(arm)))
        if refinement == 1:
            curves.extend(slim(rows, **label))
        return rows

    for v in VARIANTS:
        cell = v.pulse(before_dose=True)
        sham = interrupt(cell, rtol=rtol, refinement=refinement)
        collect(sham.before, v, "none", "both", "before")
        reference_rows = collect(sham.after["sham"], v, "none", "both", "sham", sham)
        for gate in ("loading", "transcription"):
            if gate == "loading" and v in (SPAN, RNA):
                continue
            if gate == "transcription" and v == EMPTY:
                continue
            for gene in GENES:
                split = interrupt(cell, gate, gene, rtol=rtol, refinement=refinement)
                collect(split.before, v, gate, gene, "before")
                hold, resume = [
                    collect(split.after[arm], v, gate, gene, arm, split)
                    for arm in ("hold", "resume")
                ]
                summary = recovery_summary(v.name, gate, gene, reference_rows, hold, resume)
                comparisons.append(summary)
                for arm, points in (("resume", resume), ("hold", hold)):
                    whole, samples = summarize_labels(cell, points, summary, arm)
                    ages.append(whole)
                    tags.extend(samples)
                print("recover", v.name, gate, gene, f"{summary['tgt50_h']:.4f} h", flush=True)
    write(out / "recovery.csv", comparisons)
    write(out / "chain_ages.csv", ages)
    write(out / "tagged_exchange.csv", tags)
    write(out / "recovery_balances.csv", balances_all)
    write(out / "boundaries.csv", events)
    if curves:
        write(out / "restart.csv.gz", curves)


def score(out: Path, rtol, refinement):
    points, summary, contrasts, individual = [], [], [], []
    saved = {}
    for v in (*VARIANTS, *STARTS):
        p, scores = evidence.evaluate(v, rtol=rtol)
        saved[v] = p
        individual.extend(
            dict(variant=v.name, **x) for x in evidence.trajectory_errors(saved[DIRECT], p)
        )
        points.extend(dict(variant=v.name, **x) for x in p)
        for s in scores:
            summary.append(dict(variant=v.name, **s))
            if v != DIRECT:
                refs = [DIRECT]
                if v == BOTH:
                    refs += [FOLD, RNA]
                if v in STARTS:
                    refs.append(next(c for c in VARIANTS if c.name + "_reference" == v.name))
                for ref in refs:
                    contrasts.append(
                        dict(
                            reference=ref.name,
                            variant=v.name,
                            **evidence.paired_reading(saved[ref], p, s["key"]),
                        )
                    )
        print("score", v.name, *[f"{s['mae']:.7f}" for s in scores], flush=True)
    write(out / "observations.csv", points)
    write(out / "scores.csv", summary)
    write(out / "trajectories.csv", individual)
    write(out / "score_changes.csv", contrasts)


def sensitivity(out: Path, rtol, refinement):
    """Rate hypotheses for the delivery stages only. Never tune uptake or kcat."""
    results = []
    cases = [DIRECT, EMPTY]
    cases.extend(Variant(f"fold_{k:g}", k) for k in FOLD_RATES)
    for v in cases:
        cell = v.pulse()
        tr = cell.integrate(sample_grid(16, refinement), CONTROL, rtol=rtol)
        r = project(tr)
        if v == DIRECT:
            ref = r
        row = pulse_summary(r, r, variant=v.name)
        before = v.pulse(before_dose=True)
        split = interrupt(before, "loading", "QTRT1", rtol=rtol, refinement=refinement)
        sham = interrupt(before, rtol=rtol, refinement=refinement)
        sh, h, x = [
            project(series, BLOCK_H)
            for series in (sham.after["sham"], split.after["hold"], split.after["resume"])
        ]
        recovery = recovery_summary(v.name, "loading", "QTRT1", sh, h, x)
        results.append(
            dict(
                variant=v.name,
                folding_h_inv=v.folding_h,
                nominal_wait_min=60 / v.folding_h if v.folding_h else 0,
                start=v.start,
                initial_tgt_u=row["initial_tgt_u"],
                immature_fraction=row["initial_immature_u"] / r[0]["QTRT1_total_u"],
                Asn4=row["Asn4"],
                Asn8=row["Asn8"],
                Asn_half_h=row["Asn_half_h"],
                Asn4_difference=row["Asn4"] - at(ref, 4)["fraction_Asn"],
                max_Asn_difference=max(
                    abs(a["fraction_Asn"] - b["fraction_Asn"]) for a, b in zip(r, ref, strict=True)
                ),
                max_tgt_difference_u=max(
                    abs(a["tgt_u"] - b["tgt_u"]) for a, b in zip(r, ref, strict=True)
                ),
                **{
                    k: recovery[k]
                    for k in (
                        "delivery50_min",
                        "tgt_turn_h",
                        "tgt10_h",
                        "tgt50_h",
                        "half_initial_deficit_h",
                    )
                },
            )
        )
        print("folding", v.name, results[-1]["Asn4"], flush=True)
    write(out / "folding_rates.csv", results)


def solvers(out, rtol, refinement):
    """Check 92 h QTRT2 transcription holds against another integration method.

    The original long, direct hold exposed a very small cumulative counter
    in the finite-difference Jacobian. LSODA uses a scalar tolerance for
    every state, independent of the counter exception in the BDF repeat.
    """
    results = []
    precision = DEFAULT_RTOL / 10
    for v in (DIRECT, FOLD, BOTH):
        cell = v.pulse(before_dose=True)
        runs = [
            interrupt(cell, "transcription", "QTRT2", rtol=precision, refinement=2, method=method)
            for method in ("BDF", "LSODA")
        ]
        for arm in ("before", "hold", "resume"):
            traces = [s.before if arm == "before" else s.after[arm] for s in runs]
            x, y = (project(tr, BLOCK_H) for tr in traces)
            for key in (
                "tgt_u",
                "free_qtrt2_u",
                "QTRT2_chains",
                "QTRT2_mrna",
                "fraction_Asn",
                "q_uM",
                "formed_residues",
                "reserve_oxygen_pmol",
            ):
                b, l = (np.array([r[key] for r in data]) for data in (x, y))
                i = int(np.argmax(np.abs(b - l)))
                results.append(
                    dict(
                        variant=v.name,
                        arm=arm,
                        quantity=key,
                        rtol=precision,
                        samples=len(b),
                        BDF_final=b[-1],
                        LSODA_final=l[-1],
                        max_abs_difference=abs(b[i] - l[i]),
                        max_at_h=x[i]["time_h"],
                        BDF_at_max=b[i],
                        LSODA_at_max=l[i],
                    )
                )
        print("solvers", v.name, flush=True)
    write(out / "solver_comparison.csv", results)
