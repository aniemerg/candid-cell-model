"""Replay the same 17 shared assays with and without the new chemistry.

All three arms use the original protocols and scoring functions. No
parameters are estimated here. Only the shared construction context changes.
The saved scorecard supplies the observation and mask contract, not forecasts.
"""

from argparse import ArgumentParser
from collections import Counter
from importlib import import_module
import json
from pathlib import Path
from time import perf_counter

from calibration.hela import __main__ as protocols, replay
from calibration.hela.measures import HERE, write, write_json, read
from runs.hela import shared
from runs.hela.cell import listen
from runs.hela.unified import Unified


ARMS = ("earlier", "allocation", "enabled")
MASK = ("series", "label", "x", "observed", "use", "halfwidth")
FIELDS = ("assay", "n", "mode", "unit", "plot", "axis")


def compare(a, b):
    # Same browsing threshold as the original offline scorecard.
    return "tie" if abs(b-a) <= 0.005 * max(a, b) else "lower" if b < a else "higher"


def match(key, a, b):
    for field in FIELDS:
        if a[field] != b[field]:
            raise ValueError(f"Changed {field} in {key}")
    for i, (p, q) in enumerate(zip(a["points"], b["points"], strict=True)):
        if any(p[k] != q[k] for k in MASK):
            raise ValueError(f"Changed measurements or mask in {key} at {i}")


def run(job, arm, book, recorded, scope, rtol):
    bundle = None if arm == "earlier" else Unified(scope, chemistry=arm == "enabled")
    stats = []
    def collect(trace):
        cell = trace.cell
        if cell.config.unified != bundle:
            raise ValueError(f"{job} departed from {arm} during a solve")
        stats.append(dict(
            genes=len(cell.program.genes), states=cell.size, calls=trace.rhs_calls,
            jacobians=trace.jacobians, factorizations=trace.factorizations, seconds=trace.seconds,
        ))

    start = perf_counter()
    task = replay.Replay(book, rtol)
    family = protocols.SCENARIOS[job][0]
    function = getattr(import_module("calibration.hela.replay_" + family), job)
    with shared.projection(bundle), listen(collect):
        task.run(job, function, "shared")
    if not stats:
        raise ValueError(f"{job} did not integrate a cell")
    if set(task.scores) != {k for k, v in recorded.items() if v["assay"] == job}:
        raise ValueError(f"{job} changed the set of scored endpoints")
    for key, value in task.scores.items():
        match(key, recorded[key], value)
    runtime = dict(
        arm=arm, assay=job, scores=len(task.scores), solves=len(stats),
        genes=max(r["genes"] for r in stats), states=max(r["states"] for r in stats),
        **{k: sum(r[k] for r in stats) for k in ("calls", "jacobians", "factorizations", "seconds")},
        wall_s=perf_counter()-start,
    )
    return dict(runtime=runtime, scores=task.scores, balances=task.balances, scope=scope, rtol=rtol)


def summarize(parts, jobs, dest, recorded):
    runtime, scores, points, balances = [], [], [], []
    source = {r["key"]: r for r in read(HERE / "scorecard/paired.csv")}
    for job in jobs:
        by_arm = {a: parts[a, job] for a in ARMS}
        for arm, part in by_arm.items():
            runtime.append(part["runtime"])
            balances.extend(dict(arm=arm, **row) for row in part["balances"])
        for key, first in by_arm["earlier"]["scores"].items():
            values = [by_arm[a]["scores"][key] for a in ARMS]
            for value in values:
                match(key, recorded[key], value)
            old, split, new = (row["current"] for row in values)
            s = source[key]
            scores.append(dict(
                key=key, assay=job, endpoint=s["endpoint"], n=first["n"], statistic=s["statistic"],
                unit=first["unit"], earlier=old, allocation=split, enabled=new,
                allocation_delta=split-old, chemistry_delta=new-split, net_delta=new-old,
                chemistry=compare(split, new), overall=compare(old, new),
                prior_scorecard=recorded[key]["current"], source=s["source"],
            ))
            for p, q, r in zip(*(v["points"] for v in values), strict=True):
                points.append(dict(
                    key=key, assay=job, unit=first["unit"], **{k: p[k] for k in MASK},
                    earlier=p["predicted"], allocation=q["predicted"], enabled=r["predicted"],
                    earlier_error=p["error"], allocation_error=q["error"], enabled_error=r["error"],
                ))
    write(dest/"assays.csv", scores)
    write(dest/"observations.csv.gz", points)
    write(dest/"runtime.csv", runtime)
    write(dest/"balances.csv.gz", balances)
    for field in ("chemistry", "overall"):
        print(field, dict(Counter(r[field] for r in scores)))
    print(len(scores), "scores,", len(points), "point presentations,", len(jobs), "assays")
    print("Largest difference from previous shared scorecard",
          max(abs(row["prior_scorecard"] - row["earlier"]) for row in scores))


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path(__file__).parent / "comparison")
    p.add_argument("--scope", choices=("pathways", "all"), default="all")
    p.add_argument("--rtol", type=float, default=2e-7)
    p.add_argument("--assays", nargs="+", default=protocols.SHARED, choices=protocols.SHARED)
    p.add_argument("--arms", nargs="+", default=ARMS, choices=ARMS)
    p.add_argument("--parts", type=Path, help="Optional working directory for individual assay outputs")
    p.add_argument("--combine", action="store_true", help="Read existing parts from one build without simulating")
    args = p.parse_args()
    if (args.combine or set(args.arms) != set(ARMS)) and not args.parts:
        p.error("Provide --parts for partial runs or --combine")
    book = protocols.register()
    recorded = json.loads((HERE / "scorecard/shared/replay.json").read_text())["scores"]
    parts = {}
    for arm in ARMS if args.combine else args.arms:
        print(f"=== {arm} ===", flush=True)
        for job in args.assays:
            name = f"{arm}_{job}.json"
            if args.combine:
                part = json.loads((args.parts/name).read_text())
                if (part["scope"], part["rtol"], part["runtime"]["arm"], part["runtime"]["assay"]) != (
                    args.scope, args.rtol, arm, job
                ):
                    raise ValueError(f"Mismatched configuration in {name}")
            else:
                part = run(job, arm, book, recorded, args.scope, args.rtol)
                if args.parts:
                    write_json(args.parts/name, part)
            parts[arm, job] = part
    if args.combine or set(args.arms) == set(ARMS):
        summarize(parts, args.assays, args.output, recorded)


if __name__ == "__main__":
    main()
