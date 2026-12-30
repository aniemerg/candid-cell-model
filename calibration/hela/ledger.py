"""Compare matched experimental readouts without a global 'cell score'.

Each ledger row is a traceable pair on the same measured endpoint. A
smaller error is better. Source tables, not hand-entered rounded values,
supply the comparison. Keep noncomparable observables out of any sum.
"""

from dataclasses import dataclass, asdict
from functools import lru_cache
from math import isfinite
from pathlib import Path

from .measures import HERE, read, digest, write, write_json

TRANSFER = "Transfer"
DEVELOPMENT = "Development"
OMISSION = "Internal holdout"
LIMIT = "Conditional"
STAGES = (TRANSFER, OMISSION, DEVELOPMENT, LIMIT)
Q = "Queuine and decoding"
EXPRESSION = "RNA and proteins"
ENERGY = "Energy and exchange"
GROWTH = "Growth and size"
OXYGEN = "Oxygen and survival"
DOMAINS = (Q, EXPRESSION, ENERGY, GROWTH, OXYGEN)


def file(name):
    path = Path(name)
    if not path.suffix:
        path = path.with_suffix(".csv")
    if not path.is_absolute():
        path = (
            HERE / path
            if path.parts[0] in {"frozen", "outputs", "data"}
            else HERE / "outputs" / path
        )
    return path


@lru_cache(maxsize=128)
def table(name):
    return read(file(name))


def subset(name, /, **where):
    return [r for r in table(name) if all(r[k] == str(v) for k, v in where.items())]


def one(name, /, **where):
    z = subset(name, **where)
    if len(z) != 1:
        raise ValueError(f"Expected one row for {name} {where}, found {len(z)}")
    return z[0]


@dataclass(frozen=True)
class Measure:
    key: str
    domain: str
    endpoint: str
    stage: str
    source: str
    url: str
    n: int
    statistic: str
    unit: str
    reference: str
    old: float
    model: str
    new: float
    rival: str
    simple: float | None
    change: float
    note: str
    evidence: str
    command: str


class Ledger:
    def __init__(self):
        self.rows = []
        self.keys = set()
        self.files = {}

    def group(self, domain, study, url, name, command):
        return Group(self, domain, study, url, file(name), command)

    def register(self, path):
        path = file(path)
        key = str(path.relative_to(HERE))
        if key not in self.files:
            self.files[key] = digest(path)
        return key

    def add(self, r):
        if r.stage not in STAGES or r.domain not in DOMAINS or r.key in self.keys:
            raise ValueError(r)
        if r.n < 1 or any(not isfinite(x) or x < 0 for x in (r.old, r.new)):
            raise ValueError(r)
        if r.simple is not None and (not isfinite(r.simple) or r.simple < 0):
            raise ValueError(r)
        for cmd in r.command.split():
            if not (HERE / (cmd + ".py")).is_file():
                raise ValueError(f"Missing experiment {cmd}")
        self.keys.add(r.key)
        self.rows.append(r)

    def export(self, folder):
        rows = [asdict(r) for r in self.rows]
        write(folder / "scores.csv", rows)
        write_json(folder / "scores.json", rows)
        write(
            folder / "sources.csv", (dict(path=k, sha256=v) for k, v in sorted(self.files.items()))
        )
        return rows


@dataclass(frozen=True)
class Group:
    ledger: Ledger
    domain: str
    study: str
    url: str
    path: Path
    command: str

    def values(
        self, key, endpoint, stage, n, unit, old, new, note, *, rival=None, stat="MAE", extra=()
    ):
        prev, x = old
        model, y = new
        other, z = rival if rival else ("", None)
        links = [self.ledger.register(p) for p in (self.path, *extra)]
        self.ledger.add(
            Measure(
                key,
                self.domain,
                endpoint,
                stage,
                self.study,
                self.url,
                int(n),
                stat,
                unit,
                prev,
                float(x),
                model,
                float(y),
                other,
                float(z) if z is not None else None,
                float(y) - float(x),
                note,
                " | ".join(links),
                self.command,
            )
        )

    def pair(
        self,
        key,
        description,
        stage,
        unit,
        axis,
        left,
        right,
        note,
        *,
        field="mae",
        n="n",
        rival=None,
        stat="MAE",
        labels=None,
        **where,
    ):
        names = [left, right] + ([rival] if rival is not None else [])
        rows = [one(self.path, **where, **{axis: name}) for name in names]
        counts = {int(row[n]) if isinstance(n, str) else n for row in rows}
        if len(counts) != 1:
            raise ValueError(f"Count mismatch in {key}")
        if not labels:
            labels = [x.replace("_", " ") for x in names]
        data = [(name, r[field]) for name, r in zip(labels, rows, strict=True)]
        self.values(
            key,
            description,
            stage,
            counts.pop(),
            unit,
            *data[:2],
            note,
            stat=stat,
            rival=data[2] if len(data) > 2 else None,
        )
