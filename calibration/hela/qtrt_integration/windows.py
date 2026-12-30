"""Separate initialization, interruption and dose timing in the living HeLa cell.

The windows here are simulation sensitivities, not additional Zhang assays.
Cell numbers, bath metabolites and tRNA history evolve from inoculation.
Contrasts compare cultures of the same age only.
"""

from dataclasses import replace

import numpy as np

from ..measures import write
from .simulations import (
    CONTROL,
    DIRECT,
    FOLD,
    BOTH,
    RNA,
    VARIANTS,
    GENES,
    STARTS,
    BLOCK_H,
    DOSE,
    Split,
    recovery_solver,
    sample_grid,
)
from .summarize import at, pct, project, series


AGES = (0, 1, 4, 12, 20, 40, 72)


def checkpoint(trace, time):
    """A prefix of an undosed trace including its entire medium history."""
    i = int(np.flatnonzero(trace.times == time)[0])
    return replace(trace, times=trace.times[: i + 1], states=trace.states[: i + 1])


def dose(before, condition, solver, refinement):
    """Apply the pulse to a specific endpoint and follow it for 16 h."""
    t = before.times[-1]
    tr = before.continue_with(t + sample_grid(16, refinement), condition, add_q_nM=DOSE, **solver)
    boundary = Split(before, {"next": tr}).continuity("next")
    return project(tr, t), boundary


def startup(out, rtol, refinement):
    """No interruptions. Repeat the pulse at different ages of one culture."""
    results, matched = [], {}
    for v in (*VARIANTS, *STARTS):
        cell = v.pulse(before_dose=True)
        solver = recovery_solver(cell, rtol)
        undosed = cell.integrate(AGES, CONTROL, **solver)
        for time in AGES:
            rows, boundary = dose(checkpoint(undosed, time), CONTROL, solver, refinement)
            start = rows[0]
            if v == DIRECT:
                matched[time] = rows
            ref = matched[time]
            differences = series(rows, "fraction_Asn") - series(ref, "fraction_Asn")
            i = int(np.argmax(np.abs(differences)))
            aa = lambda r: r[-1]["formed_residues"] - r[0]["formed_residues"]
            base = dict(
                variant=v.name,
                age_h=time,
                **boundary,
                cells_at_dose=start["cells"],
                growth_at_dose=start["growth_h"],
                Asn_at_dose=start["fraction_Asn"],
                q_at_dose_uM=start["q_uM"],
                immature_at_dose_u=start["immature_qtrt1_u"],
                tgt_at_dose_u=start["tgt_u"],
                tgt_change_at_dose_u=start["tgt_u"] - ref[0]["tgt_u"],
                Asn4=at(rows, 4)["fraction_Asn"],
                Asn8=at(rows, 8)["fraction_Asn"],
                Asn4_change=at(rows, 4)["fraction_Asn"] - at(ref, 4)["fraction_Asn"],
                Asn8_change=at(rows, 8)["fraction_Asn"] - at(ref, 8)["fraction_Asn"],
                peak_Asn_change=differences[i],
                peak_dose_h=rows[i]["dose_h"],
                residues_change_pct=pct(aa(rows), aa(ref)),
            )
            for gene in GENES:
                for quantity in ("mrna_synthesis_h", "mrna", "chains_h", "chains", "ready_u_h"):
                    key = gene + "_" + quantity
                    base[key] = start[key]
                    base[key + "_change"] = start[key] - ref[0][key]
            results.append(base)
        print("uninterrupted ages", v.name, flush=True)
    write(out / "startup.csv", results)


# Decisions follow the first matched run. Half recovery of TGT occurs
# around 13–20 h when Asn is already close to saturated. Challenge the
# same living cells earlier and later with otherwise identical doses.
DOSE_LAGS = (0, 2, 6, 12, 20, 36)


def post_block(out, rtol, refinement):
    """Vary dose time without changing the 20 h block or overwriting history."""
    runs, controls, results = {}, {}, []
    for v in (DIRECT, FOLD, RNA, BOTH):
        cell = v.pulse(before_dose=True)
        solver = recovery_solver(cell, rtol)
        times = np.asarray(DOSE_LAGS) + BLOCK_H
        sham = cell.integrate(np.r_[0, times], CONTROL, **solver)
        for t in times:
            controls[v, t], _ = dose(checkpoint(sham, t), CONTROL, solver, refinement)
        for gate in ("loading", "transcription"):
            if gate == "loading" and v in (RNA, BOTH):
                continue
            for gene in GENES:
                off = replace(CONTROL, **{gate: ((gene, 0.0),)})
                blocked = cell.integrate([0, BLOCK_H], off, **solver)
                arms = {"hold": off, "resume": CONTROL}
                phases = {
                    a: blocked.continue_with(times, cond, **solver) for a, cond in arms.items()
                }
                for t in times:
                    wait = t - BLOCK_H
                    branches = [
                        dose(checkpoint(phases[a], t), cond, solver, refinement)
                        for a, cond in arms.items()
                    ]
                    (h, hb), (r, rb) = branches
                    s = controls[v, t]
                    # Only compare at matched dose lag and culture age.
                    if v == DIRECT:
                        runs[gate, gene, t] = [series(x, "fraction_Asn") for x in (r, h, s)]
                    direct_r, direct_h, direct_s = runs[gate, gene, t]
                    yr, yh, ys = (series(x, "fraction_Asn") for x in (r, h, s))
                    changes = yr - direct_r
                    # Subtract the simultaneous effect in sham. This is a
                    # contrast of contrasts, not an estimate of causal mediation.
                    specific = changes - (ys - direct_s)
                    rescue_effect = yr - yh
                    interaction = rescue_effect - (direct_r - direct_h)

                    def peak(values):
                        k = int(np.argmax(np.abs(values)))
                        return values[k], r[k]["dose_h"]

                    row = dict(
                        variant=v.name,
                        gate=gate,
                        gene=gene,
                        block_h=BLOCK_H,
                        delay_to_dose_h=wait,
                        culture_age_h=t,
                        discontinuities=hb["unequal_coordinates"] + rb["unequal_coordinates"],
                        resume_q_step_pmol=rb["q_step_pmol"],
                        hold_q_step_pmol=hb["q_step_pmol"],
                    )
                    for name, u in (("resume", r), ("hold", h), ("sham", s)):
                        row[name + "_cells"] = u[0]["cells"]
                        row[name + "_tgt_u"] = u[0]["tgt_u"]
                        row[name + "_q_uM"] = u[0]["q_uM"]
                        row[name + "_Asn0"] = u[0]["fraction_Asn"]
                        row[name + "_Asn4"] = at(u, 4)["fraction_Asn"]
                        row[name + "_Asn8"] = at(u, 8)["fraction_Asn"]
                        row[name + "_aa16"] = u[-1]["formed_residues"] - u[0]["formed_residues"]
                    for name, d in (
                        ("resume_vs_direct", changes),
                        ("sham_adjusted", specific),
                        ("resume_vs_hold", rescue_effect),
                        ("interaction", interaction),
                    ):
                        row[name + "_peak"], row[name + "_peak_h"] = peak(d)
                        row[name + "_4h"] = d[int(np.flatnonzero(series(r, "dose_h") == 4)[0])]
                    row["aa16_resume_vs_hold_pct"] = pct(row["resume_aa16"], row["hold_aa16"])
                    results.append(row)
                print("dose lags", v.name, gate, gene, flush=True)
    write(out / "dose_lags.csv", results)
