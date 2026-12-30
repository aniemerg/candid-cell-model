"""Solve the saved boundary decisions without integrating or importing the HeLa cell."""

import os

for variable in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

import argparse
import json
from pathlib import Path

from .files import write_csv, write_json
from .port import budget_rows, compact, decide, open_solver


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument(
        "input", type=Path, help="matched directory containing mapping.json and boundary.json"
    )
    args.add_argument("--output", type=Path, required=True)
    v = args.parse_args()
    if v.input.resolve() == v.output.resolve():
        args.error("Choose an output directory separate from the live examples")
    solver = open_solver(json.loads((v.input / "mapping.json").read_text()))
    source = json.loads((v.input / "boundary.json").read_text())
    # Only the named inputs and a switch for diagnostics are needed.
    # The integrated culture never uses saved rates as future inputs.
    replay = {
        name: decide(solver, f["inputs"], ranges=bool(f["frozen_plan"]["ranges"]))
        for name, f in source.items()
    }
    v.output.mkdir(parents=True, exist_ok=True)
    write_json(v.output / "boundary.json", replay)
    write_csv(v.output / "budgets.csv", budget_rows(replay))
    write_csv(v.output / "port.csv", (compact(name, f) for name, f in replay.items()))
    for key, f in replay.items():
        z = compact(key, f)
        print(
            f"{key:10} {z['time_h']:g} h    {z['actual_aa_s'] / 1e6:.5g} M aa/cell/s    "
            f"L uptake {z['uptake_L_fmol_h']:.5g} fmol/cell/h"
        )


if __name__ == "__main__":
    main()
