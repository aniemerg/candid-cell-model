"""Run the matched HeLa QTRT comparison into a fresh local directory."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from subprocess import run
import tempfile

from ..measures import read, write
from . import compatibility, experiments, windows
from .duration import durations
from .budgets import budgets
from .clocks import clocks
from .mapping import mapping
from .rna_timing import timing
from .simulations import DEFAULT_RTOL

SECTIONS = {
    "pulse": experiments.pulse,
    "recovery": experiments.recover,
    "observed": experiments.score,
    "rates": experiments.sensitivity,
    "mapping": mapping,
    "timing": timing,
    "startup": windows.startup,
    "lags": windows.post_block,
    "solvers": experiments.solvers,
    "durations": durations,
    "budgets": budgets,
    "clocks": clocks,
}

# One score or timing contrast at a time. Numeric shifts are kept in
# their own units. In particular, numerical noise in whole-well counts
# should not be interpreted as a modulation of carbon metabolism.
COLUMNS = {
    "chain_ages": (
        ("variant", "gate", "gene", "arm"),
        (
            "new_chain_half_h",
            "new_complex_half_h",
            "new_target_in_complex_half_h",
            "new_target_in_Asn_half_h",
            "post_completion_share_4h",
            "Asn_post_completion_share_8h",
            "post_completion_share_at_response_half",
        ),
    ),
    "clock_transfer": (
        ("variant", "gene"),
        ("mrna_arrival50_min", "delivery50_min", "tgt50_h", "tgt50_h_change", "intact_Asn4_change"),
    ),
    "selectivity": (
        ("source", "dose_nM", "mask", "renewal"),
        (
            "min_allowance_any_fixed_ratio",
            "min_allowance_model_ratio",
            "lower_bound",
            "upper_bound",
        ),
    ),
    "controls": (
        ("variant", "decoding", "arm"),
        (
            "Asn4",
            "Asn8",
            "Asn16",
            "tgt16_u",
            "Asn_half_h",
            "residues_change_pct",
            "versus_direct_residues_pct",
        ),
    ),
    "recovery": (
        ("variant", "gate", "gene"),
        (
            "mrna_arrival50_min",
            "completion50_min",
            "delivery50_min",
            "mature_chain50_h",
            "tgt_turn_h",
            "tgt10_h",
            "tgt50_h",
            "half_initial_deficit_h",
            "resume_Asn4",
            "resume_Asn8",
            "aa16_resume_vs_hold_pct",
        ),
    ),
    "attribution": (
        ("variant", "dose_h"),
        ("tgt_change_u", "Asn_change", "residual_u", "Asn_residual"),
    ),
    "trajectories": (
        ("variant", "series"),
        ("candidate_mae", "mae_change", "max_prediction_shift"),
    ),
    "score_changes": (("reference", "variant", "key"), ("mae_change",)),
    "dose_lags": (
        ("variant", "gate", "gene", "delay_to_dose_h"),
        (
            "resume_vs_direct_peak",
            "resume_vs_hold_peak",
            "sham_adjusted_peak",
            "interaction_peak",
            "resume_vs_hold_4h",
        ),
    ),
    "durations": (
        ("variant", "gate", "gene", "block_h"),
        (
            "fall_arrival50_min",
            "fall_delivery50_min",
            "QTRT1_scarcer_h",
            "tgt50_h",
            "half_initial_deficit_h",
            "interaction_peak",
            "tgt50_h_change",
            "min_free_QTRT2_u",
        ),
    ),
    "startup": (("variant", "age_h"), ("tgt_change_at_dose_u", "Asn4_change", "peak_Asn_change")),
    "capacity": (("variant",), ("active_capacity_u", "active_ceiling", "actual_Asn_exchange_u")),
    "joint_capacity": (
        ("variant", "dose_nM", "start_h", "end_h"),
        (
            "active_capacity_u",
            "all_eligible_capacity_u",
            "modeled_capacity_with_free_q_u",
            "all_eligible_favorable_shortfall_u",
        ),
    ),
    "folding_rates": (("variant",), ("Asn4", "delivery50_min", "tgt_turn_h", "tgt50_h")),
}


def compare(out):
    results = []
    for table, (keys, metrics) in COLUMNS.items():
        filename = table + ".csv"
        if not (out / filename).is_file():
            continue
        before = read(out / filename)
        after = read(out / "tight" / filename)
        for x, y in zip(before, after, strict=True):
            if any(x[k] != y[k] for k in keys):
                raise ValueError("Comparison rows differ in " + filename)
            for field in metrics:
                if not (x[field] or y[field]):
                    continue
                a, b = (float(v[field]) if v[field] else None for v in (x, y))
                diff = None if a is None or b is None else b - a
                results.append(
                    dict(
                        table=table,
                        scenario="/".join(x[k] for k in keys),
                        quantity=field,
                        baseline=a,
                        refined=b,
                        signed_difference=diff,
                    )
                )
    if results:
        write(out / "refinement.csv", results)


def run_section(section, target, rtol, refine):
    print(f"Starting {section}, rtol {rtol:g}, grid ×{refine}", flush=True)
    SECTIONS[section](target, rtol, refine)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--output", type=Path, help="A fresh destination. Default is a temporary directory."
    )
    p.add_argument("--only", choices=tuple(SECTIONS), nargs="+", help="Run selected sections only")
    p.add_argument(
        "--workers", type=int, choices=(1, 2, 3, 4), default=1, help="Independent local processes"
    )
    p.add_argument(
        "--quick",
        action="store_true",
        help="Skip refinement and the solver comparison unless requested explicitly",
    )
    p.add_argument(
        "--plot-python",
        metavar="PYTHON",
        help="Also draw the figures with a Python that has Matplotlib",
    )
    a = p.parse_args()
    chosen = list(dict.fromkeys(a.only or SECTIONS))
    if a.quick and not a.only:
        chosen.remove("solvers")
    if a.plot_python and not {"pulse", "recovery", "observed"}.issubset(chosen):
        p.error("Plots use pulse, recovery and observed together")
    if a.output:
        out = a.output.resolve()
        if out.exists() and (not out.is_dir() or any(out.iterdir())):
            p.error("Use an empty output directory to preserve previous runs")
        out.mkdir(parents=True, exist_ok=True)
    else:
        out = Path(tempfile.mkdtemp(prefix="hela-qtrt-"))
    print(f"Saving to {out}", flush=True)
    tasks = []
    for target, rtol, refine in [(out, DEFAULT_RTOL, 1), (out / "tight", DEFAULT_RTOL / 10, 2)]:
        if a.quick and refine > 1:
            continue
        wanted = [s for s in chosen if refine == 1 or s not in ("timing", "solvers")]
        if not wanted:
            continue
        experiments.parameters(target, rtol, refine, wanted)
        # Analytic timing has no ODE tolerance. The independent solver
        # calculation already uses the finer grid for both methods.
        tasks.extend((section, target, rtol, refine) for section in wanted)
    if a.workers == 1:
        for task in tasks:
            run_section(*task)
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as executor:
            # On macOS, spawn must import the worker by module name.
            jobs = [executor.submit(SECTIONS[name], *args) for name, *args in tasks]
            for job in jobs:
                job.result()
    if {"budgets", "observed"}.issubset(chosen):
        for root in [out] if a.quick else [out, out / "tight"]:
            compatibility.derive(root, root)
    if not a.quick:
        compare(out)
    if a.plot_python:
        run([a.plot_python, "-B", str(Path(__file__).with_name("plot.py")), str(out)], check=True)
    print("Finished", out, flush=True)


if __name__ == "__main__":
    main()
