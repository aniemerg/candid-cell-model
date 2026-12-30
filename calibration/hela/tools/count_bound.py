"""Why does the CCL-2 low-glucose count trajectory fail at 96 hours?

For the live population in runs.hela.cell, g >= 0 (expression.py)
and h <= h(1) (survival.py). For any trajectory with no external removal,
N(t+d)/N(t) >= exp(-h(1)*d). This is independent of glucose, unknown
earlier cell counts, growth rates and the amount of glycogen in the cells.
The comparison requires continuous culture and the same counting efficiency.
"""

from dataclasses import replace
from math import exp, log
from pathlib import Path
import sys

from runs.hela.cell import Cell, ADAPTED
from runs.hela.shared import configure
from runs.hela.survival import calibrated
from ..glucose_counts import setup, GLUCOSE, SOURCE
from ..measures import OUT, read, write, write_json

DEST = OUT / "count_bound"


def observed():
    path = SOURCE / "sci_2025_remaining.csv"
    rows = {int(r["time_h"]): r for r in read(path) if r["medium"] == "M2"}

    def interval(t):
        r = rows[t]
        y = float(r["cell_concentration_cells_mL"])
        u = float(r["digitization_uncertainty_cells_mL"])
        return y, y - u, y + u

    return interval(72), interval(96)


def constraints():
    (a, al, ah), (b, bl, bh) = observed()
    for tag in ("stain", "first", "last", "linear_fit", "clear_fit", "late_loss"):
        s = calibrated(tag)
        h = s.hazard(1.0)
        floor = exp(-h * 24)
        yield dict(
            law=tag,
            time_h=24,
            start=a,
            end=b,
            ratio=b / a,
            read_min=bl / ah,
            read_max=bh / al,
            maximum_loss_h=h,
            minimum_required_h=log(a / b) / 24,
            minimum_required_h_read=log(al / bh) / 24,
            minimum_ratio=floor,
            minimum_count=a * floor,
            minimum_count_read=al * floor,
            extra_removal_h=max(0.0, log(a / b) / 24 - h),
            min_extra_removal_h_read=max(0.0, log(al / bh) / 24 - h),
            max_relative_count_recovery=b / a / floor,
            max_relative_count_recovery_read=bh / al / floor,
            incompatible_with_readings=al * floor > bh,
        )


def simulate(law, tag, rtol):
    # Re-anchor at the actual 72 h point, with a fresh mean-cell state.
    # These are boundary sensitivities. The molecular state at 72 h
    # was not measured. The bound above needs none of these choices.
    start = observed()[0][0]
    cfg, u = setup("adaptive", start, GLUCOSE["M2"])
    cfg = replace(configure(cfg), survival=calibrated(law))
    if tag != "replete":
        u = replace(u, glucose_mM=0.0)
    c = Cell(cfg)
    x = c.start.copy()
    if tag == "max_stress":
        x[ADAPTED] = 1.0
    z = c.integrate((0.0, 1.0, 2.0, 4.0, 8.0, 12.0, 16.0, 20.0, 24.0), u, start=x, rtol=rtol).rows()
    for r in z:
        yield dict(
            law=law,
            initial=tag,
            rtol=rtol,
            time_h=72 + r["time_h"],
            **{
                k: r[k]
                for k in (
                    "cells",
                    "glucose_mM",
                    "glutamine_mM",
                    "adapted",
                    "growth_h",
                    "hazard_h",
                    "net_count_rate_h",
                    "PI_fraction",
                    "population_error",
                    "carbon_error_pmol",
                    "protein_error_pg",
                    "min_energy_fmol",
                )
            },
        )


def experiment(dest=DEST):
    bounds = list(constraints())
    write(dest / "interval.csv", bounds)
    print("PI law", bounds[0], flush=True)
    data = []
    for law in ("stain", "clear_fit", "late_loss"):
        for tag in ("replete", "depleted", "max_stress"):
            for rtol in (2e-7, 2e-8):
                data += list(simulate(law, tag, rtol))
            print(law, tag, round(data[-1]["cells"]), flush=True)
    write(dest / "profiles.csv", data)
    write_json(
        dest / "basis.json",
        dict(
            count="https://doi.org/10.3390/sci7030105 Fig 1, M2 at 72 and 96 h. Counts per mL with ±3000 graphical uncertainty. "
            "The study does not establish viable-cell recovery, continuous medium, or constant sampling efficiency.",
            source="https://doi.org/10.1074/jbc.M113.490581 PI fractions at 16 and 24 h determine the stress hazard alternatives except late_loss. "
            "The late_loss law exactly reused the 72–96 h count slope under maximal stress and arrest. It is circular here.",
            bound="For nonnegative proliferation g and maximum removal hazard H, d ln(live cells)/dt = g − h ≥ −H, so the minimum ratio is exp(−24H). "
            "Read limits use the lowest plausible starting bar and highest plausible final bar for the most favorable comparison. "
            "Extra removal is the additional mean h^-1 required at zero proliferation and maximal loss. Alternatively, max relative count recovery "
            "is the end/start efficiency ratio that could give the observed counts at that floor. No efficiency correction is applied.",
            sensitivity="Simulate just the last interval from the observed 72 h concentration with fresh shared-cell stocks. "
            "Replete starts with the original 5.55 mM glucose, depleted with zero, and max_stress with zero and a maximal adaptation variable. "
            "Other initial stocks are identical including glycogen (these are deliberately distinct possible initial conditions). "
            "No data-derived adjustment of the primary PI calibration. The algebraic bound covers other nonnegative glucose histories too.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
