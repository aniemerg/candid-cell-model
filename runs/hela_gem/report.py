"""Small matched trajectories, exchange ledgers and merge examples."""

from dataclasses import asdict
from pathlib import Path

import numpy as np
import scipy

from runs.hela.cell import POS

from .adapter import Adapter, shared_cell
from .culture import Culture, advance
from .files import write_csv, write_json
from .genome_report import add_genome_window, whole_report
from .material import Policy, medium
from .network import BATH, EXT, NAMES
from .observe import boundary_example, host_columns, measure
from .port import budget_rows, compact, configuration
from .units import MOLECULES_PER_FMOL as F


def stitched(parts):
    """Endpoints use the pre-exchange bath. Save post-exchange inputs separately."""
    return [sample for i, segment in enumerate(parts) for sample in segment.samples[int(i > 0) :]]


def coarse(c, condition, stops, *, sample_h=1.0, rtol=2e-7):
    """Original solver and original feed history. Leucine is absent from its inputs."""
    rows, trace, t = [], None, 0.0
    # HeLa integrates per-cell adenylate and residue counters and actual
    # viable counts. Integrate d(counter)*mean(N) on a one-minute grid
    # from this same solution without altering the host RHS or feed offsets.
    indices = [
        POS[s]
        for s in (
            "formed_residues",
            "glycolytic_atp_fmol",
            "oxidative_atp_fmol",
            "translation_atp_fmol",
            "other_atp_fmol",
            "salvage_atp_fmol",
        )
    ]
    cumulative = np.zeros(len(indices))
    for stop in stops:
        keep = [float(x) for x in np.arange(t, stop, sample_h) if x < stop] + [float(stop)]
        minutes = np.linspace(t, stop, int(np.ceil((stop - t) * 60)) + 1)
        grid = sorted(set(keep) | set(minutes))
        if trace is None:
            trace = c.integrate(grid, condition, rtol=rtol)
        else:
            trace = trace.continue_with(grid, condition, renew_carbon=True, rtol=rtol)
            keep = keep[1:]
        pop = trace.states[:, POS["population"]] * c.well.initial_cells / 1000.0
        changes = np.diff(trace.states[:, indices], axis=0) * (0.5 * (pop[:-1] + pop[1:]))[:, None]
        amounts = cumulative + np.vstack((np.zeros_like(cumulative), changes.cumsum(axis=0)))
        for time, i in zip(keep, np.searchsorted(trace.times, keep), strict=True):
            z = c.observe(time, trace.states[i], trace.inputs)
            value = amounts[i]
            rows.append(
                dict(
                    **host_columns(z),
                    incorporated_pmol=value[0] / F,
                    atp_made_pmol=value[1] + value[2],
                    atp_protein_pmol=value[3],
                    atp_background_pmol=value[4],
                    atp_salvage_pmol=value[5],
                    oxygen_pmol=z["glucose_oxygen_pmol"]
                    + z["gln_oxygen_pmol"]
                    + z["reserve_oxygen_pmol"],
                )
            )
        cumulative = amounts[-1]
        t = stop
    return rows


def segment_rows(a, segments, arm, *, detail=False):
    rows, errors, flows, windows, paths = [], [], [], [], []
    ends = {part.end.time_h for part in segments}
    for s in stitched(segments):
        row, err, ledger = measure(a, s)
        key = dict(arm=arm, time_h=s.time_h)
        rows.append(dict(arm=arm, **row))
        errors.append({**key, **err})
        if s.time_h in ends or s.time_h == segments[0].samples[0].time_h or detail:
            flows.extend({**key, **r} for r in ledger)
            paths.append({**key, **dict(zip(NAMES, s.state[a.y.paths], strict=True))})
    for segment in segments:
        for sample in segment.windows:
            u = sample.inputs
            plan = u.resources.plan
            r = a.cell.rhs(sample.time_h, sample.state, u, expose=True).allocation
            z = dict(
                arm=arm,
                time_h=sample.time_h,
                window_h=u.resources.interval_h,
                L_mM=r.boundary.medium_mm[EXT["L"]],
                Q_mM=r.boundary.gln_mm,
                sustained_protein_fraction=plan.forecast[0],
                instantaneous_protein_fraction=r.result.scale,
                sustained_birth_fraction=plan.forecast[2],
            )
            add_genome_window(z, plan.genome)
            if plan.ranges:
                actual = a.solver.live_ranges(r.boundary, r.result)
                for k, (lo, hi) in plan.ranges.items():
                    extents = a.solver.readouts[k]
                    low_now, high_now = actual[k]
                    z.update(
                        {
                            k + "_plan_min": lo,
                            k + "_plan_max": hi,
                            k + "_selected": extents @ plan.paths,
                            k + "_live_min": low_now,
                            k + "_live_max": high_now,
                            k + "_live": extents @ r.result.paths,
                        }
                    )
            windows.append(z)
    return rows, errors, flows, windows, paths


def summarize(rows, errors=()):
    z = rows[-1]
    keys = (
        "cells",
        "translation_aa_s",
        "growth_h",
        "glucose_net_pmol",
        "glutamine_in_pmol",
        "lactate_out_pmol",
        "new_protein_pg",
        "lost_protein_pg",
        "incorporated_pmol",
        "recycled_pmol",
        "leucine_in_pmol",
        "atp_protein_pmol",
        "atp_background_pmol",
        "atp_paths_pmol",
        "atp_made_pmol",
        "atp_processing_pmol",
        "atp_tagging_pmol",
        "induced_residues_pmol",
        "induced_leucine_pmol",
        "atp_induced_pmol",
        "oxygen_pmol",
        "rna_pmol",
        "reused_rna_pmol",
        "dna_pmol",
        "pc_pmol",
        "FA_made_pmol",
        "FA_imported_pmol",
        "sterol_pmol",
        "albumin_entry_pmol",
        "albumin_digested_pmol",
        "albumin_leucine_pmol",
        "riboflavin_pmol",
        "whole_network_ATP_pmol",
        "whole_network_O2_pmol",
        "GSH_fmol",
        "GSH_made_pmol",
        "GSH_exported_pmol",
        "charged_cyt_pmol",
        "mitochondrial_incorporation_pmol",
        "ups_pending_fmol",
    )
    ans = {k: z[k] for k in keys if k in z}
    if errors:
        ans["max_abs_balance_residuals"] = {
            k: max(abs(d[k]) for d in errors) for k in errors[0] if "error" in k
        }
        ans["minima"] = {k: min(d[k] for d in errors) for k in errors[0] if k.startswith("min_")}
    return ans


def record(out, adapter, arms, *, controls=None, detail=False, parameters=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    histories, checks, flows, windows, paths = [], [], [], [], []
    summary, feeds = {}, []
    for arm, parts in arms.items():
        rr, bb, ff, ww, pp = segment_rows(adapter, parts, arm, detail=detail)
        histories.extend(rr)
        checks.extend(bb)
        flows.extend(ff)
        windows.extend(ww)
        paths.extend(pp)
        summary[arm] = summarize(rr, bb)
        parts[-1].end.save(out / f"{arm}.json", adapter)
        for part in parts:
            s = part.samples[0]
            w = s.inputs.resources
            b = w.feed.bath(s.state, adapter.y, adapter.net, adapter.cell.well.medium_ml)
            feeds.append(
                dict(
                    arm=arm,
                    time_h=s.time_h,
                    until_h=part.end.time_h,
                    full_renewal=s.time_h == 0
                    or np.array_equal(w.feed.reference, s.state[adapter.y.paths]),
                    glucose_input_mM=s.inputs.condition.glucose_mM,
                    glutamine_input_mM=s.inputs.condition.glutamine_mM,
                    oxygen_mM=s.inputs.condition.oxygen_mM,
                    lactate_input_mM=s.inputs.condition.lactate_mM,
                    pyruvate_input_mM=s.inputs.condition.pyruvate_mM,
                    lactate_reference_pmol=w.feed.history.lactate,
                    pyruvate_reference_pmol=w.feed.history.pyruvate,
                    glucose_reference_pmol=w.feed.history.glucose,
                    gln_reference_pmol=w.feed.history.glutamine,
                    **{k + "_mM": v for k, v in zip(BATH, b, strict=True)},
                )
            )
    if controls:
        summary["coarse"] = summarize(controls)
        write_csv(out / "coarse.csv", controls)
    write_csv(out / "trajectory.csv", histories)
    write_csv(out / "balances.csv", checks)
    write_csv(out / "materials.csv", flows)
    write_csv(out / "path_pmol.csv", paths)
    write_csv(out / "windows.csv", windows)
    write_csv(out / "feeds.csv", feeds)
    write_json(out / "summary.json", summary)
    whole_report(out, adapter, arms)
    write_json(
        out / "parameters.json",
        dict(
            host="e0cedf0c5236553f9ce45d97475d952a3b659e9e",
            network=adapter.net.meta["revision"],
            python_solver="scipy.integrate.solve_ivp(BDF), scipy.optimize.linprog(HiGHS, one thread)",
            numpy=np.__version__,
            scipy=scipy.__version__,
            policy=asdict(adapter.policy),
            packed_states=adapter.y.size,
            host_states=adapter.cell.size,
            planning_windows={k: sum(len(p.windows) for p in parts) for k, parts in arms.items()},
            rhs_evaluations={k: sum(p.evaluations for p in parts) for k, parts in arms.items()},
            counter_scope="Per continuous trajectory, including common segments. SciPy nfev excludes Jacobian estimation.",
            well=asdict(adapter.cell.well),
            run=parameters,
            units="h, mM, fmol/living cell, fmol/living cell/h and pmol/well; positive uptake",
            coarse_amounts="Per-cell counters weighted by adjacent viable counts at intervals up to one minute.",
            event_samples="Pre-change. Window rows report the subsequent interval's initial rates.",
            scope="Conditional average-cell model. Effective capacities and assumed external supplies.",
        ),
    )
    return summary


def matched(
    out,
    *,
    policy=Policy(),
    interval=2.0,
    rtol=2e-7,
    cells=50000.0,
    volume_ml=5 / 3,
    detail=False,
    ranges=True,
    report=print,
):
    """One common history and three possible futures differing only in leucine."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    c = shared_cell(cells, volume_ml)
    a = Adapter(c, policy)
    start = Culture.start(a)
    control = coarse(c, start.condition, (8.0, 16.0, 24.0), rtol=rtol)

    def segment(phase, culture, stop):
        report(f"{phase}   {culture.time_h:g}–{stop:g} h")
        return advance(
            a,
            culture,
            stop,
            interval=interval,
            ranges=ranges,
            rtol=rtol,
            include=tuple(culture.time_h + minutes / 60 for minutes in (1, 3, 6, 15, 30)),
        )

    pre = segment("Common history", start, 8.0)
    pre.end.save(out / "before_withdrawal.json", a)
    fed = segment("Feed control", pre.end.renew(a, medium()), 16.0)
    depleted = segment("Leucine withdrawal", pre.end.renew(a, medium(L=0.0)), 16.0)
    depleted.end.save(out / "before_refeed.json", a)
    # Exercise a genuine on-disk restart for the recovery arm.
    _, continued = Culture.load(out / "before_refeed.json", adapter=a)
    arms = {
        "fed": [pre, fed, segment("Feed control", fed.end.renew(a, medium()), 24.0)],
        "withdrawn": [
            pre,
            depleted,
            segment("Continued withdrawal", depleted.end.renew(a, medium(L=0.0)), 24.0),
        ],
        "refed": [pre, depleted, segment("Refed", continued.renew(a, medium()), 24.0)],
    }
    examples = {
        "fed": fed.windows[0],
        "withdrawn": depleted.windows[0],
        "depleted": arms["withdrawn"][-1].windows[0],
        "refed": arms["refed"][-1].windows[0],
    }
    fixtures = {k: boundary_example(a, s) for k, s in examples.items()}
    write_json(out / "boundary.json", fixtures)
    write_json(out / "mapping.json", configuration(a.solver))
    write_csv(out / "budgets.csv", budget_rows(fixtures))
    write_csv(out / "port.csv", (compact(name, f) for name, f in fixtures.items()))
    return record(
        out,
        a,
        arms,
        controls=control,
        detail=detail,
        parameters=dict(protocol="matched", interval_h=interval, rtol=rtol, ranges=ranges),
    )
