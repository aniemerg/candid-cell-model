"""Run matched redox interruptions. No parameters are fitted here."""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path

import numpy as np

from runs.hela.__main__ import arguments, setup
from calibration.hela.measures import write

HERE = Path(__file__).resolve().parent
GENES = ("GOT1", "GOT2", "MDH2")
READ = (
    "time_h", "cells", "growth_h", "translation_aa_s", "cyt_atp_fmol",
    "shuttle_nadh_fmol_h", "ast_glu_fmol_h", "got2_budget_fmol_h", "got2_spare_fmol_h",
    "redox_ratio", "lactate_out_fmol_h", "oxygen_fmol_h", "fraction_Asn",
    "glucose_in_fmol_h", "gln_in_fmol_h", "nadh_error_fmol", "energy_error_fmol",
)
STOP = 24.0


def passage(t, series, half):
    """First upward crossing, linearly interpolated between observation times."""
    for j in range(1, len(t)):
        if series[j] >= half > series[j - 1]:
            return t[j - 1] + (t[j] - t[j - 1]) * (half - series[j - 1]) / (series[j] - series[j - 1])
    return None


def simulate(scope, target=GENES):
    cell, normal, _ = setup(arguments(["pulse", "--unified", scope, "--cells", "250000", "--q-nm", "10"]))
    rows, summary = [], []
    # Keep the same well after removing a block. High time resolution around
    # runoff, otherwise a 0.25 h grid for interpolated half-recovery times.
    before = np.array([0.0, 0.05, 1.0, 4.0, 12.0, STOP])
    after = np.r_[0.0, 1/3600, 5/3600, 30/3600, 1/60, .05, .1, .15, .2, np.arange(.25, 48.01, .25)]
    take = set((0, 1/60, .1, .25, 1, 4, 12, 24, 36, 48))
    for gene in target:
        for arm in ("uninterrupted", "loading_stopped", "half_activity"):
            condition = normal if arm == "uninterrupted" else (
                replace(normal, loading=((gene, 0.0),)) if arm == "loading_stopped"
                else replace(normal, activity=((gene, 0.5),))
            )
            if arm != "uninterrupted" or gene == target[0]:
                first = cell.integrate(before, condition)
                last = first.continue_with(STOP + after, normal)
                # Only the specified readouts are needed. Avoid accumulating
                # thousands of per-gene columns for every time on the grid.
                before_rows = [cell.observe(t, x, first.inputs, genes=target)
                               for t, x in zip(before, first.states, strict=True)]
                restored = [cell.observe(t, x, last.inputs, genes=target)
                            for t, x in zip(last.times, last.states, strict=True)]
                if arm == "uninterrupted":
                    matched = first, last, before_rows, restored
            else:
                first, last, before_rows, restored = matched
            for phase, samples in (("intervention", before_rows), ("restored", restored)):
                for j, row in enumerate(samples):
                    if phase == "restored" and after[j] not in take:
                        continue
                    rows.append(dict(
                        gene=gene, arm=arm, phase=phase, **{k: row[k] for k in READ},
                        completed_h=row[gene + "_chains_h"], chains=row[gene + "_chains"],
                        immature_u=row[gene + "_immature_u"], delivered_u_h=row[gene + "_delivered_u_h"],
                        dimers_u=row[gene + "_particles_u"], competent_u=row[gene + "_competent_u"],
                    ))
            def trajectory(key):
                baseline = np.array([r[key] for r in matched[3]])
                return np.array([r[key] for r in restored]) / baseline
            def half(key):
                relative = trajectory(key)
                # A direct catalytic release immediately removes inhibition.
                # A few numerical ulps of residual change are not a recovery.
                return passage(after, relative, (1.0 + relative[0]) / 2) if relative[0] < .99 else None
            summary.append(dict(
                gene=gene, arm=arm, hours_off=STOP,
                end_chain_fraction=trajectory(gene + "_chains")[0],
                end_active_fraction=trajectory(gene + "_competent_u")[0],
                end_shuttle_ratio=before_rows[-1]["shuttle_nadh_fmol_h"] / matched[2][-1]["shuttle_nadh_fmol_h"],
                restart_shuttle_ratio=trajectory("shuttle_nadh_fmol_h")[0],
                half_completion_h=half(gene + "_chains_h"),
                half_delivery_h=half(gene + "_delivered_u_h"),
                half_dimer_h=half(gene + "_competent_u"),
                half_shuttle_h=half("shuttle_nadh_fmol_h"),
                **{k: before_rows[-1][k] for k in READ[5:13]},
                seconds=first.seconds + last.seconds,
                rhs_calls=first.rhs_calls + last.rhs_calls,
                jacobians=first.jacobians + last.jacobians,
                factorizations=first.factorizations + last.factorizations,
            ))
            print(gene, arm, f"{summary[-1]['end_shuttle_ratio']:.4f}", summary[-1]["half_shuttle_h"], flush=True)
    return summary, rows


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--scope", default="redox", choices=("redox", "pathways", "all"))
    p.add_argument("--target", choices=GENES)
    p.add_argument("--output", type=Path, default=HERE)
    args = p.parse_args()
    summary, rows = simulate(args.scope, (args.target,) if args.target else GENES)
    write(args.output / (args.scope + "_recovery.csv"), summary)
    write(args.output / (args.scope + "_interruption.csv"), rows)


if __name__ == "__main__":
    main()
