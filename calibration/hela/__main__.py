"""Rebuild measured HeLa comparisons and optionally run the current projection."""

from argparse import ArgumentParser
from importlib import import_module
import json
from pathlib import Path
from tempfile import mkdtemp

from .ledger import Ledger
from .measures import HERE, digest, write
from . import replay

# Each first scenario reproduces the recorded model for the named assay.
# There is no assumption that one preparation wins on all endpoints.
SCENARIOS = {
    "carrier": (
        "history",
        "traffic constant fast weaker stronger feedback slow base_fast hung specific",
    ),
    "salvage": ("q", "hung phosphorylation return fast base_fast specific"),
    "routes": ("history", "specific base_fast hung constant"),
    "pulse": ("q", "finite renewal finite_export"),
    "fresh": ("history", "joint constant carrier exchange one_hour two_hours slow fast intact"),
    "conditioning": ("history", "matched utilization measured conditioned"),
    "limitation": (
        "history",
        "net_partial net_growth net_utilization net_full free_growth free_partial free_utilization partial growth full utilization measured matched",
    ),
    "s3": ("q", "late reference pulse small_bath large_bath"),
    "restoration": ("q", "fresh aged complete unchanged tp_only joint ungated"),
    "respiration": ("q", "capacity fraction reference raw weak"),
    "expression": ("expression", "combined whole mito focused global"),
    "matrix": ("energy", "local_HK uncoupled_HK previous no_glycogen"),
    "acute": (
        "energy",
        "coupled original storage reserve both smaller larger maintenance short long",
    ),
    "day": (
        "energy",
        "coupled original storage reserve both smaller larger maintenance short long",
    ),
    "pgk": ("energy", "primary revised reference lumped activated joint buffered"),
    "density": (
        "growth",
        "density unrestricted constant_72 capacity_0.5 capacity_2 batch_5.5 batch_25",
    ),
    "counts": ("growth", "constant_72 adaptive unrestricted daily adaptive_free density"),
    "viable": ("growth", "stain arrest late_loss clear_fit linear_fit"),
    "stain": ("growth", "stain late_loss clear_fit linear_fit"),
    "feeding": (
        "growth",
        "stain arrest constant large sparse dense uncrowded room pyruvate high_gln no_feed late_loss",
    ),
    "rna": ("oxygen", "entry full onset hif direct_hif control"),
    "protein": ("oxygen", "full half control onset entry hif direct_hif glycolysis"),
    "exchange": (
        "oxygen",
        "full half control onset entry hif direct_hif glycolysis adaptive slower",
    ),
}

# Assays with explicit experimental inputs and a fixed-kinetics option.
# Do not change the order or meaning of the primary scenario in each.
SHARED = (
    "pulse",
    "carrier",
    "salvage",
    "routes",
    "s3",
    "expression",
    "matrix",
    "acute",
    "day",
    "pgk",
    "density",
    "viable",
    "stain",
    "feeding",
    "rna",
    "protein",
    "exchange",
)
for name in SHARED:
    family, choices = SCENARIOS[name]
    SCENARIOS[name] = (family, choices + " shared")


def register():
    book = Ledger()
    for domain in ("q", "expression", "energy", "growth", "oxygen", "history"):
        import_module(f"{__package__}.panel_{domain}").add(book)
    return book


def parse(argv=None):
    p = ArgumentParser(
        description="Compare observable errors in HeLa. Use --live to simulate the current code, or read the included replay by default."
    )
    p.add_argument(
        "--output", type=Path, help="Destination, defaults to a fresh temporary directory"
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--compare",
        action="store_true",
        help="Rerun the full study-specific suite and the shared cell, then align identical observations",
    )
    mode.add_argument(
        "--shared",
        nargs="*",
        metavar="ASSAY",
        help="Use a single common HeLa parameter set across all supported assays or a subset",
    )
    mode.add_argument(
        "--live",
        nargs="*",
        metavar="ASSAY",
        help="Recompute all connected assays, or name a subset",
    )
    p.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="ASSAY=SCENARIO",
        help="Use a different scenario in a live assay",
    )
    p.add_argument(
        "--list",
        action="store_true",
        help="Show assays and supported scenarios in default-first order",
    )
    p.add_argument(
        "--rtol",
        type=float,
        default=None,
        help="Relative tolerance for live cell solves (default 2e-7)",
    )
    p.add_argument("--tables-only", action="store_true", help="Skip the offline graphical report")
    p.add_argument(
        "--replay", type=Path, help="Read the given saved replay.json without rerunning the cell"
    )
    a = p.parse_args(argv)
    if a.list:
        for job, (_, values) in SCENARIOS.items():
            print(f"{job:14s} {values}")
        return
    if a.compare:
        if a.set:
            p.error("--compare uses the recorded study scenarios")
        a.live = []
    if a.shared is not None:
        if a.set:
            p.error("--set is for assay-specific replays. --shared fixes the model.")
        a.live = a.shared or list(SHARED)
        if any(job not in SHARED for job in a.live):
            p.error("Shared scenarios available for " + ", ".join(SHARED))
        a.set = [job + "=shared" for job in a.live]
    if a.live is not None and a.replay:
        p.error("Choose --live or --replay")
    if a.live is None and (a.set or a.rtol is not None):
        p.error("--set and --rtol require --live")
    if a.rtol is None:
        a.rtol = 2e-7
    if not 0.0 < a.rtol < 0.01:
        p.error("Choose a positive relative tolerance below 0.01")
    tasks = {}
    if a.live is not None:
        for job in a.live or list(SCENARIOS):
            if job not in SCENARIOS:
                p.error(f"Unknown assay {job}. See --list.")
            tasks[job] = SCENARIOS[job][1].split()[0]
    for raw in a.set:
        job, _, value = raw.partition("=")
        if job not in tasks or value not in SCENARIOS[job][1].split():
            p.error(f"Invalid selection {raw} for this replay. See --list.")
        tasks[job] = value
    a.tasks = tasks
    return a


def simulate(book, tasks, rtol):
    result = replay.Replay(book, rtol)
    for job, scenario in tasks.items():
        family = SCENARIOS[job][0]
        func = getattr(import_module(f"{__package__}.replay_{family}"), job)
        result.run(job, func, scenario)
    return result.serialize()


def load(path):
    data = json.loads(path.read_text())
    if data["schema"] != 1:
        raise ValueError("Unsupported replay schema")
    altered = any(
        not (HERE / f).is_file() or digest(HERE / f) != h for f, h in data["files"].items()
    )
    return data, altered or data["signature"] != replay.signature()


def main(argv=None):
    a = parse(argv)
    if a is None:
        return
    book = register()
    target = a.output.resolve() if a.output else Path(mkdtemp(prefix="hela-comparison-"))
    target.mkdir(exist_ok=True, parents=True)
    common = None
    paired = None
    if a.tasks:
        data = simulate(book, a.tasks, a.rtol)
        if a.compare:
            common = simulate(book, {k: "shared" for k in SHARED}, a.rtol)
        status = "Simulated"
    else:
        src = a.replay or HERE / "scorecard/replay.json"
        data, changed = load(src)
        if data.get("companion") == "shared/replay.json":
            common, stale = load(src.parent / "shared/replay.json")
            changed |= stale
        status = "Saved"
        if changed:
            status = "Saved · code or data changed"
            print(
                "Warning: this saved replay predates input or code changes. Use --live for new scores."
            )
    by = {r.key: r for r in book.rows}
    for k, r in data["scores"].items():
        if k not in by or by[k].n != r["n"] or abs(by[k].new - r["recorded"]) > 1e-8:
            raise ValueError(
                f"A different endpoint was recorded for {k}. Supply a matching replay."
            )
    rows = book.export(target)
    if common is not None:
        comparison, paired = replay.pair(rows, data, common)
        replay.export(target / "shared", common)
        data["companion"] = "shared/replay.json"
        write(target / "paired.csv", comparison)
        write(target / "paired_sensitivity.csv", replay.summarize(paired["run"]))
        write(
            target / "paired_points.csv",
            (
                dict(
                    key=k,
                    assay=r["assay"],
                    series=v["series"],
                    label=v["label"],
                    x=v["x"],
                    use=v["use"],
                    observed=v["observed"],
                    halfwidth=v["halfwidth"],
                    uncertainty=r["uncertainty"],
                    unit=r["unit"],
                    mode=r["mode"],
                    study=v["reference"],
                    shared=v["predicted"],
                    study_error=v["reference_error"],
                    shared_error=v["error"],
                    absolute_error_change=abs(v["error"]) - abs(v["reference_error"])
                    if v["use"]
                    else None,
                )
                for k, r in paired["run"]["scores"].items()
                for v in r["points"]
            ),
        )
        print(f"Paired {len(comparison)} readouts across {len(common['jobs'])} shared assays.")
    replay.export(target, data)
    if not a.tables_only:
        from .dashboard import render

        render(target, rows, data, status, paired)
    print(f"\n{len(rows)} comparisons from {len(set(r.url for r in book.rows))} source links.")
    print(f"{status} · {len(data['scores'])} matched scores across {len(data['jobs'])} assays.")
    for k, r in data["scores"].items():
        if abs(r["change"]) > 2.0e-5 * max(1.0, r["recorded"]):
            print(f"{k:24} {r['recorded']:.5g} → {r['current']:.5g} ({r['change']:+.3g})")
    print(target / ("scores.csv" if a.tables_only else "index.html"))


if __name__ == "__main__":
    main()
