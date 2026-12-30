"""Residual-led alternatives to the four-substrate reference (commit c23a390b4).

Both acid-gel totals are systematically overpredicted late, with a large
early/late reversal for Tyr. Compare an unreactive Tyr fraction to the
same fraction in both acid-gel species and to two different plateaus.
This is an effective accessibility hypothesis. Acid-gel recovery and
slowly exchanging subpopulations may produce similar curves. In parallel
check whether early overprediction at low dose supports a finite transit.
"""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from .measures import OUT, native, write
from .pulse import Choice, cross_validate, fit, inputs, train
from .qdata import DOSES, SPECIES, TIMES

REVISIONS = (
    Choice("equal"),
    Choice("transit", ramp=True),
    Choice("protected_tyr", protection="tyr"),
    Choice("protected_acid", protection="both"),
    Choice("protected_pair", protection="independent"),
    Choice("transit_tyr", ramp=True, protection="tyr"),
    Choice("transit_pair", ramp=True, protection="independent"),
    Choice("array_tyr", "array", "census", protection="tyr"),
    Choice("sequence_tyr", "sequence", "census", protection="tyr"),
    Choice("array_ratio_tyr", "array_ratio", protection="tyr"),
)


def omit_time(choices, destination):
    """One whole nominal time across both doses and all measured total curves."""
    target = inputs()[0].measured[:, :4]
    rows, overview = [], []
    for choice in choices:
        cv = np.full_like(target, np.nan)
        for k in range(1, len(TIMES)):
            mask = np.ones_like(target, dtype=bool)
            mask[:, :, k] = False
            result, y = fit(choice, mask)
            cv[:, :, k] = y[:, :, k]
            rows.append(dict(model=choice.name, time_h=TIMES[k], training_n=result["fit"]["n"],
                             converged=result["converged"], limits=" ".join(result["limit"]),
                             **native(y[:, :, k], target[:, :, k])))
        overview.append(dict(model=choice.name, **native(cv[:, :, 1:], target[:, :, 1:])))
        write(destination / "omitted_times.csv", rows)
        write(destination / "omitted_time_summary.csv", overview)
        print(choice.name, "time blocks", overview[-1]["mae"], flush=True)


def run(destination=OUT / "pulse_revision", choices=REVISIONS, mode="all"):
    if mode in ("all", "fit"):
        train(choices, destination)
    if mode in ("all", "curve"):
        cross_validate(choices, destination)
    if mode in ("all", "time"):
        omit_time(choices, destination)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path, default=OUT / "pulse_revision")
    ap.add_argument("--mode", choices=("fit", "time", "curve", "all"), default="all")
    ap.add_argument("--models", nargs="+")
    args = ap.parse_args()
    selected = [c for c in REVISIONS if not args.models or c.name in args.models]
    run(args.dest, selected, args.mode)
