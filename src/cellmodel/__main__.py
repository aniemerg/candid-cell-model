"""Show a run without executing it.

    uv run python -m cellmodel examples.filament.declared.run separate

Prints what each contribution declared, who depends on whom, the start, the
questions asked and everything the checks found.
"""

from __future__ import annotations

import importlib
import sys

from cellmodel.model import Run, _show


def show(run: Run) -> str:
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
    lines += ["", f"checks found {len(found)}" + (":" if found else ". Nothing was executed.")]
    for d in found:
        lines += ["", d.render()]
    if run.expectations:
        lines += ["", f"{len(run.expectations)} paper answers attached as expectations. None was computed here."]
    return "\n".join(lines)


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__)
        return 2
    module = importlib.import_module(argv[0])
    name = argv[1] if len(argv) > 1 else "separate"
    run = getattr(module, name)
    if not isinstance(run, Run):
        print(f"{argv[0]}.{name} is not a run.")
        return 2
    print(show(run))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
