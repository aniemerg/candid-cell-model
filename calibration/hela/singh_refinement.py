"""Resolve a SciPy BDF warning seen while collecting the complete scenario grid.

The saved trajectories are finite. Compare the prospective primary and
the reference to an independent implicit solver and tightened tolerances.
"""

from pathlib import Path
import sys
from . import singh
from .measures import read, OUT, write


def run(dest=OUT / "singh"):
    baseline = read(singh.LOCK / "predictions.csv")
    out = []
    for tag in ("stain", "constant"):
        for g in singh.LEVELS:
            frozen = [r for r in baseline if r["scenario"] == tag and int(r["glucose"]) == g]
            for method, tol in (("BDF", 2.0e-9), ("Radau", 2.0e-8)):
                fine = singh.simulate(tag, g, rtol=tol, method=method)
                for r, s in zip(frozen, fine, strict=True):
                    if float(r["time_h"]) != s["time_h"]:
                        raise ValueError("Sampling mismatch")
                row = dict(
                    scenario=tag,
                    glucose=g,
                    method=method,
                    rtol=tol,
                    fold_frozen=float(frozen[-1]["count_fold"]),
                    fold=fine[-1]["count_fold"],
                )
                for key in ("count_fold", "glucose_mM", "glutamine_mM"):
                    row["max_delta_" + key] = max(
                        abs(float(r[key]) - s[key]) for r, s in zip(frozen, fine, strict=True)
                    )
                for key in ("carbon_error_pmol", "gln_error_pmol", "energy_error_fmol"):
                    row["max_" + key] = max(abs(s[key]) for s in fine)
                out.append(row)
                print(tag, g, method, round(row["max_delta_count_fold"], 9), flush=True)
    write(dest / "refinement.csv", out)


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "singh")
