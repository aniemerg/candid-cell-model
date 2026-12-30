"""Rescore connected-cell simulations against the same experimental inputs.

The fixed score history in ledger.py never changes on a replay. Each run
adds a separately labeled set of matched points and current errors. A
user can vary a scenario or change the code and compare to the earlier
forecast without replacing any of the historical outputs.
"""

from collections import Counter
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import isfinite, log2
from pathlib import Path
from statistics import mean
from time import perf_counter
import platform
import numpy
import scipy

from .ledger import file
from .tools.sensitivity import summarize
from .measures import HERE, ROOT, digest, write, write_json


@dataclass(frozen=True)
class Point:
    series: str
    x: float
    label: str
    observed: float
    predicted: float
    reference: float
    use: bool = True
    halfwidth: float | None = None


def point(series, x, label, observed, predicted, reference, *, use=True, width=None):
    return Point(
        series,
        float(x),
        str(label),
        float(observed),
        float(predicted),
        float(reference),
        bool(use),
        None if width is None else float(width),
    )


def signature():
    """Track the model, experiments and supplied observations used by replays."""
    paths = sorted(
        [
            *(ROOT / "runs/hela").glob("*.py"),
            *(ROOT / "runs/hela").glob("*.json"),
            HERE / "tools/sensitivity.py",
            *(p for p in HERE.glob("*.py") if p.name != "dashboard.py"),
            *(
                p
                for p in (HERE / "frozen").rglob("*")
                if p.is_file() and p.suffix in {".csv", ".gz", ".json"}
            ),
            *(HERE / "data").rglob("*.csv"),
            *(HERE / "data").rglob("*.csv.gz"),
        ]
    )
    h = sha256()
    for p in paths:
        h.update(str(p.relative_to(ROOT)).encode() + b"\0" + digest(p).encode())
    return h.hexdigest()


class Replay:
    def __init__(self, book, rtol):
        self.index = {r.key: r for r in book.rows}
        self.rtol = rtol
        self.scores = {}
        self.balances = []
        self.inputs = {}
        self.jobs = []
        self.assay = None
        self.scenario = None

    def run(self, name, func, scenario):
        self.assay, self.scenario = name, scenario
        start = perf_counter()
        n = len(self.scores)
        print(f"Running {name} · {scenario}", flush=True)
        func(self, scenario)
        count = len(self.scores) - n
        if not count:
            raise ValueError(f"No readouts for {name}")
        print(f"  {count} comparisons in {perf_counter() - start:.1f} s", flush=True)
        self.jobs.append(dict(assay=name, scenario=scenario, measures=count))

    def source(self, *names):
        for name in names:
            p = file(name)
            self.inputs[str(p.relative_to(HERE))] = digest(p)

    def balance(self, condition, rows):
        # Report magnitudes in the individual native units. Never form a
        # mixed-unit error norm. Different protocols expose different pools.
        for key in rows[0]:
            if ("_error" not in key and not key.startswith("min_")) or key == "min_time":
                continue
            v = [float(r[key]) for r in rows if r.get(key) is not None]
            if not v:
                continue
            if not all(map(isfinite, v)):
                raise ValueError(f"Invalid state in {self.assay}/{condition} {key}")
            self.balances.append(
                dict(
                    assay=self.assay,
                    scenario=self.scenario,
                    condition=condition,
                    quantity=key,
                    extremum="minimum" if key.startswith("min_") else "max_abs",
                    value=min(v) if key.startswith("min_") else max(map(abs, v)),
                )
            )

    def measure(
        self,
        key,
        points,
        *,
        mode="native",
        plot="dot",
        axis="",
        unit="",
        uncertainty="",
        caption="",
        variant=None,
    ):
        if key in self.scores:
            raise ValueError(f"Already measured {key}")
        r = self.index[key]
        if mode not in ("log2", "native") or plot not in ("line", "dot", "scatter"):
            raise ValueError(mode)
        rows = []
        seen = Counter()
        for v in points:
            if not all(isfinite(z) for z in [v.x, v.observed, v.predicted, v.reference]):
                raise ValueError(f"{key} requires finite observations and simulations")
            if v.halfwidth is not None and (v.halfwidth < 0 or not isfinite(v.halfwidth)):
                raise ValueError("Invalid uncertainty")
            if mode == "log2" and min(v.observed, v.predicted, v.reference) <= 0:
                raise ValueError("No pseudocounts in log scoring")
            seen[v.series, v.x, v.label] += 1
            err = (lambda a: log2(a / v.observed)) if mode == "log2" else (lambda a: a - v.observed)
            rows.append(dict(**asdict(v), error=err(v.predicted), reference_error=err(v.reference)))
        active = [x for x in rows if x["use"]]
        if len(active) != r.n or max(seen.values(), default=0) != 1:
            raise ValueError(f"{key} has {len(active)} scored vs {r.n} expected or duplicate rows")
        # Include the measured inputs at t=0 in figures but not in errors.
        current = mean(abs(v["error"]) for v in active)
        old = mean(abs(v["reference_error"]) for v in active)
        if abs(old - r.old) > max(2.0e-6, 2.0e-6 * r.old):
            raise ValueError(f"Reference score changed for {key} ({old} vs {r.old})")
        self.scores[key] = dict(
            key=key,
            assay=self.assay,
            scenario=variant or self.scenario,
            n=len(active),
            mode=mode,
            unit=unit or r.unit,
            plot=plot,
            axis=axis,
            uncertainty=uncertainty,
            caption=caption,
            recorded=r.new,
            current=current,
            reference=old,
            change=current - r.new,
            bias=mean(v["error"] for v in active),
            worst=max(abs(v["error"]) for v in active),
            points=rows,
        )

    def serialize(self):
        return dict(
            schema=1,
            versions=dict(
                python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__
            ),
            signature=signature(),
            rtol=self.rtol,
            jobs=self.jobs,
            files=self.inputs,
            scores=self.scores,
            balances=self.balances,
        )


def export(folder, data):
    write_json(Path(folder) / "replay.json", data)
    scores = list(data["scores"].values())
    if scores:
        write(folder / "sensitivity.csv", summarize(data))
        write(
            folder / "current.csv",
            ({k: v for k, v in r.items() if k not in {"points", "crossings"}} for r in scores),
        )
        write(folder / "points.csv", (dict(key=r["key"], **v) for r in scores for v in r["points"]))
    timings = [dict(key=r["key"], **v) for r in scores for v in r.get("crossings", ())]
    if timings:
        write(folder / "crossings.csv", timings)
    if data["balances"]:
        write(folder / "balances.csv", data["balances"])


def pair(rows, study, shared):
    """Align two immutable replays, point by point, without refitting.

    The paired display uses study-specific simulations as its reference.
    A match requires the same measurements, scoring masks and units.
    """
    if study["signature"] != shared["signature"] or study["rtol"] != shared["rtol"]:
        raise ValueError("Paired replays require the same code, observations and tolerance")
    results, table, compare = [], [], {}
    for row in rows:
        k = row["key"]
        if k not in shared["scores"]:
            continue
        a, b = study["scores"][k], shared["scores"][k]
        if b["scenario"] != "shared" or a["scenario"] == "shared":
            raise ValueError(f"Expected separate study and shared results for {k}")
        for field in ("assay", "n", "mode", "unit", "plot", "axis"):
            if a[field] != b[field]:
                raise ValueError(f"Different {field} for {k}")
        points = []
        for x, y in zip(a["points"], b["points"], strict=True):
            if any(
                x[field] != y[field]
                for field in ("series", "label", "x", "observed", "use", "halfwidth")
            ):
                raise ValueError(f"Cannot pair observations in {k}")
            points.append(dict(y, reference=x["predicted"], reference_error=x["error"]))
        old, new = a["current"], b["current"]
        diff = new - old
        compare[k] = dict(b, points=points, reference=old, recorded=new, change=0.0)
        if a.get("crossings") or b.get("crossings"):
            before = {t["label"]: t for t in a["crossings"]}
            compare[k]["crossings"] = [
                dict(t, reference_h=before[t["label"]]["predicted_h"]) for t in b["crossings"]
            ]
        results.append(
            dict(
                row,
                reference=row["model"],
                model="Shared cell",
                old=old,
                new=new,
                change=diff,
                rival="",
                simple=None,
            )
        )
        table.append(
            dict(
                key=k,
                assay=b["assay"],
                endpoint=row["endpoint"],
                stage=row["stage"],
                n=b["n"],
                statistic=row["statistic"],
                unit=row["unit"],
                study_model=a["scenario"],
                study_error=old,
                shared_error=new,
                shared_minus_study=diff,
                study_bias=a["bias"],
                shared_bias=b["bias"],
                source=row["url"],
            )
        )
    if set(shared["scores"]) != set(compare):
        raise ValueError("A paired score was not registered")
    return table, dict(rows=results, run=dict(shared, scores=compare))
