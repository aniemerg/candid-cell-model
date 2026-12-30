"""Stationary RNA transit and transcription restart at reference growth.

The cell's linear transit flux supplies the generator. Dilution removes
per-cell inventory, so survival here means arrival before dilution.
Percentiles condition on successful arrival. No parameters are fitted.
"""

from pathlib import Path

import numpy as np
from scipy.linalg import expm, solve
from scipy.optimize import brentq

from runs.hela.qtrt_rna import GENES, QtrtRNA
from ..measures import write
from .simulations import BLOCK_H, RNA

SPEEDS = (1.0, 1.5, 2.5, 3.5, 5.0)
STEP_MIN = (0, 1, 5, 10, 20, 30, 60, 120, 240, 480, 1440)


def generator(process, j, growth):
    """Column generator and unit recruitment from the actual flux law."""
    zero = np.zeros(process.shape)
    no_input = np.zeros(len(GENES))
    cols = []
    for k in range(process.shape[1]):
        basis = zero.copy()
        basis[j, k] = 1.0
        cols.append(process.flux(basis, no_input, growth).dstate_copies_h[j])
    A = np.asarray(cols).T
    request = no_input.copy()
    request[j] = 1.0
    entry = process.flux(zero, request, growth).dstate_copies_h[j]
    b = entry / entry.sum()
    c = np.zeros(len(b))
    c[-1] = process.rates_h[j, -1]
    return A, b, c, float(entry.sum())


def quantities(process, j, growth, target):
    A, b, c, entry_per_arrival = generator(process, j, growth)
    residence = solve(-A, b)
    downstream = solve(-A.T, c)
    survival = float(c @ residence)
    stage_conditional_h = residence * downstream / survival
    mean_h = float(stage_conditional_h.sum())

    def tail(t):
        return float(downstream @ expm(A * t) @ b / survival)

    quantiles = [brentq(lambda t: tail(t) - (1 - p), 0, mean_h * 100) for p in (0.1, 0.5, 0.9)]
    # Before loss, the elongation split has the cell's early probability.
    # Among successful arrivals, weight the early path by its survival.
    if process.mode == "processed":
        rates = process.rates_h[j]
        pass_prob = rates / (rates + growth)
        early_survival = (
            float(np.prod(pass_prob[:2]))
            * process.early_probability[j]
            * float(np.prod(pass_prob[4:]))
        )
        early_given_arrival = float(early_survival / survival)
        early_at_split = float(process.early_probability[j])
    else:
        early_given_arrival = None
        early_at_split = None
    steady = residence * target / survival
    return (
        A,
        b,
        c,
        steady,
        stage_conditional_h,
        quantiles,
        mean_h,
        survival,
        early_at_split,
        early_given_arrival,
        entry_per_arrival,
    )


def restart(A, b, c, steady, target, loss):
    """Exact constant-growth block and restart of transit plus cytosolic RNA."""
    n = len(b)
    L = np.zeros((n + 1, n + 1))
    L[:n, :n] = A
    L[n, :n] = c
    L[n, n] = -loss
    balanced = np.r_[steady, target / loss]
    at_restart = expm(L * BLOCK_H) @ balanced

    def response(t):
        evolution = expm(L * t)
        hold = evolution @ at_restart
        resume = balanced + evolution @ (at_restart - balanced)
        # Contrast with continued block and unblocked sham, as in recovery_summary.
        sham = balanced
        ha = float(c @ hold[:n])
        ra = float(c @ resume[:n])
        sa = float(c @ sham[:n])
        arrival = (ra - ha) / (sa - ha)
        mrna = (resume[n] - hold[n]) / (sham[n] - hold[n])
        return float(arrival), float(mrna)

    return response


def timing(out, rtol=2e-7, refinement=1):
    """Write analytic sensitivity tables. Solver tolerances do not enter expm."""
    out = Path(out)
    cell = RNA.pulse(before_dose=True)
    growth = cell.context.growth
    targets = (
        cell.program.messages.birth_h[cell.transit_indices]
        * cell.program.initial[0, cell.transit_indices]
    )
    losses = cell.program.messages.loss[cell.transit_indices] + growth
    summary, stages, steps = [], [], []
    for speed in SPEEDS:
        for mode in ("span", "processed"):
            process = QtrtRNA(mode, speed)
            for j, gene in enumerate(GENES):
                target, loss = float(targets[j]), float(losses[j])
                (
                    A,
                    b,
                    c,
                    steady,
                    stage_h,
                    qs,
                    mean_h,
                    survival,
                    early,
                    early_arrival,
                    entry_per_arrival,
                ) = quantities(process, j, growth, target)
                label = dict(gene=gene, mode=mode, velocity_kb_min=speed)
                summary.append(
                    dict(
                        **label,
                        growth_h_inv=growth,
                        target_arrival_copies_h=target,
                        recruitment_copies_h=target * entry_per_arrival,
                        arrival_survival=survival,
                        early_at_split=early,
                        full_at_split=None if early is None else 1 - early,
                        early_given_arrival=early_arrival,
                        full_given_arrival=None if early_arrival is None else 1 - early_arrival,
                        mean_min=60 * mean_h,
                        p10_min=60 * qs[0],
                        p50_min=60 * qs[1],
                        p90_min=60 * qs[2],
                        transit_copies=float(steady.sum()),
                    )
                )
                for k, stage in enumerate(process.stages):
                    stages.append(
                        dict(
                            **label,
                            stage=stage,
                            forward_h_inv=process.rates_h[j, k],
                            occupancy_copies=float(steady[k]),
                            conditional_mean_min=60 * float(stage_h[k]),
                        )
                    )
                response = restart(A, b, c, steady, target, loss)
                arrival50 = brentq(lambda t: response(t)[0] - 0.5, 0, 24)
                mrna50 = brentq(lambda t: response(t)[1] - 0.5, 0, 100)
                for minutes in STEP_MIN:
                    arrival, mrna = response(minutes / 60)
                    steps.append(
                        dict(
                            **label,
                            block_h=BLOCK_H,
                            minutes_after_restart=minutes,
                            arrival_contrast=arrival,
                            mrna_contrast=mrna,
                            arrival50_min=60 * arrival50,
                            mrna50_h=mrna50,
                        )
                    )
    write(out / "rna_timing.csv", summary)
    write(out / "rna_stages.csv", stages)
    write(out / "rna_restart.csv", steps)


if __name__ == "__main__":
    import sys

    timing(Path(sys.argv[1]))
