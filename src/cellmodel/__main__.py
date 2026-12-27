"""Run a description and print what it established.

    uv run python -m cellmodel examples.ch01_filament.cells            list the runs in a module
    uv run python -m cellmodel examples.ch01_filament.cells cell_1     execute one run
    uv run python -m cellmodel examples.ch13_physics.run two_seconds --sensed 1
    uv run python -m cellmodel examples.ch19_foundations.pump two_seconds --step 1/4
    uv run python -m cellmodel examples.ch17_marker.run tie --until 5/2
    uv run python -m cellmodel examples.ch17_marker.run tie --describe

``--sensed P`` senses every rate each P time units and holds it between.
``--step H`` uses a fixed numerical step of H and says the answer is approximate.
``--until T`` stops at T. ``--describe`` prints the description and what the
checks found, and executes nothing. Times are in the run's own unit.

The exit status is 0 for a settled result, 1 when something was left open, and
2 when the run was refused or not found.
"""

from __future__ import annotations

import argparse
import importlib
import sys
from fractions import Fraction

from cellmodel.model import ExecutionRefused, ExecutionUnavailable, Run, _show, left_edge
from cellmodel.units import Quantity


def describe(run: Run) -> str:
    """The description, the start, the questions and what the checks found. Nothing is executed."""
    model = run.model
    lines = [model.describe(), ""]
    lines.append("who relies on whom")
    for c in model.contributions:
        relies = ", ".join(sorted(model.depends_on(c.name))) or "nobody"
        lines.append(f"  {c.name:<12} {relies}")
    span = f", from 0 to {run.until}" if run.until is not None else ", no clock"
    lines += ["", f"run: {run.label}{span}"]
    for key in sorted(run.start):
        lines.append(f"  start      {key} = {_show(run.start[key])}")
    for key in sorted(run.parameters):
        lines.append(f"  override   {key} = {run.parameters[key]}")
    for rule in model.rules:
        lines.append(f"  joint rule {rule}")
    for obs in run.observations:
        when = f"at {obs.at}" if obs.at is not None else "over the whole run"
        lines.append(f"  observe    {', '.join(obs.what)} {when}")
    found = run.check()
    lines += ["", f"checks found {len(found)}" + (":" if found else ".")]
    for d in found:
        lines += ["", d.render()]
    lines += ["", "Nothing was executed."]
    return "\n".join(lines)


def runs_in(module: object) -> dict[str, Run]:
    return {name: value for name, value in vars(module).items() if isinstance(value, Run)}


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="python -m cellmodel", description=__doc__.split("\n")[0])
    parser.add_argument("module", help="a module that defines runs, such as examples.ch01_filament.cells")
    parser.add_argument("run", nargs="?", help="the name of a run in that module")
    parser.add_argument("--until", type=Fraction, help="stop at this time, in the run's time unit")
    parser.add_argument("--sensed", type=Fraction, metavar="P", help="sense rates every P and hold them")
    parser.add_argument("--step", type=Fraction, metavar="H", help="a fixed numerical step of H")
    parser.add_argument("--describe", action="store_true", help="show the description and execute nothing")
    args = parser.parse_args(argv)

    module = importlib.import_module(args.module)
    available = runs_in(module)
    if args.run is None:
        print(f"runs in {args.module}")
        for name, run in available.items():
            span = f"to {run.until}" if run.until is not None else "no clock"
            print(f"  {name:<22} {run.label} ({span})")
        return 0
    if args.run not in available:
        print(f"{args.module} has no run named {args.run}. It has: {', '.join(available) or 'none'}.")
        return 2
    run = available[args.run]
    if args.describe:
        print(describe(run))
        return 0
    if run.until is None:
        print(describe(run))
        print("This run has no clock. There is nothing to advance.")
        return 2
    unit = run.until.unit
    if args.sensed is not None:
        run = run.sensed(every=Quantity(args.sensed, unit))
    if args.step is not None:
        run = run.solved_by(left_edge(Quantity(args.step, unit)))
    try:
        result = run.execute(until=None if args.until is None else Quantity(args.until, unit))
    except (ExecutionRefused, ExecutionUnavailable) as refused:
        print(refused)
        return 2
    print(result.render())
    return 0 if result.status != "open" else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
