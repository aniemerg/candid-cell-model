"""Reproduce the local HeLa / Human-GEM comparisons serially, offline."""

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

from argparse import ArgumentParser
from pathlib import Path

from runs.hela_gem.material import Policy
from runs.hela_gem.report import matched

from .assays import exchange, leucine, serum, valine
from .comparisons import (
    challenges,
    depletion,
    membranes,
    projection,
    sensitivity,
    uninterrupted,
)
from .genome_experiments import diagnostics, variability
from .ledgers import ledgers
from .recovery import recovery
from .rerouting import rerouting
from .trafficking import maturation

SECTIONS = dict(
    matched=matched,
    projection=projection,
    batch=uninterrupted,
    dose=leucine,
    serum=serum,
    exchange=exchange,
    valine=valine,
    recovery=recovery,
    depletion=depletion,
    challenges=challenges,
    membranes=membranes,
    sensitivity=sensitivity,
    ledgers=ledgers,
    diagnostics=diagnostics,
    variability=variability,
    rerouting=rerouting,
    maturation=maturation,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--section",
        action="append",
        choices=tuple(SECTIONS),
        help="Run only these sections, in sequence. Default runs all.",
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    def report(line):
        print(line, flush=True)

    options = dict(policy=Policy(), interval=2.0, rtol=2.0e-7, report=report)
    for name in args.section or SECTIONS:
        report(f"\n[{name}]")
        path = args.output / "matched" if name == "matched" else args.output
        SECTIONS[name](path, **options)
    report(f"Written to {args.output}")


if __name__ == "__main__":
    main()
