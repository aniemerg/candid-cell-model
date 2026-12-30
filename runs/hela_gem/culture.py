"""Segmented batch integration, immutable feeding history and live restarts."""

import json
from dataclasses import asdict, dataclass, field, replace
from hashlib import sha256
from math import isfinite
from pathlib import Path

import numpy as np

from runs.hela.cell import Condition, Inputs, MediumHistory

from .adapter import LEDGER, Adapter, Feed, shared_cell
from .material import EXTRA, Policy, medium
from .network import BATH, NAMES, STORES, TASKS
from .units import AA


def fingerprint(a):
    from .port import projection

    packed = (
        tuple(a.cell.program.names),
        a.cell.size,
        EXTRA,
        AA,
        NAMES,
        BATH,
        STORES,
        LEDGER,
        a.y.size,
        a.initial[a.y.waiting].tolist(),
        a.stock_target.tolist(),
        a.target.tolist(),
        a.structure.pc,
        sha256(a.net.paths.tobytes()).hexdigest(),
        a.net.meta["revision"],
        asdict(a.cell.config),
        a.message_fmol.tolist(),
        a.structure.rrna_bases.tolist(),
        a.composition.mt.tolist(),
        a.composition.sites.tolist(),
        projection(a.solver),
    )
    if a.maturation is not None:
        packed += ("CD98", a.maturation.retained)
    return sha256(json.dumps(packed, sort_keys=True).encode()).hexdigest()


@dataclass(frozen=True)
class Culture:
    time_h: float
    state: np.ndarray
    condition: Condition
    feed: Feed
    # Gross directional extents by isozyme and task, pmol/well. This
    # passive ledger does not add 35k unknowns to an implicit ODE.
    history: dict[int, np.ndarray] = field(default_factory=dict)
    products: dict[str, float] = field(default_factory=dict)

    @classmethod
    def start(cls, adapter, *, condition=Condition(glucose_mM=5.0), bath=None):
        x = adapter.initial.copy()
        return cls(0.0, x, condition, adapter.renew(x, medium() if bath is None else bath))

    def renew(self, adapter, bath, condition=None):
        # A branch starts at exactly the preceding accepted state. Medium
        # is specified by signed exchange offsets, never a fresh cell.
        feed = adapter.renew(self.state, bath, previous=self.feed.history)
        return replace(
            self,
            feed=feed,
            condition=self.condition if condition is None else condition,
        )

    def save(self, path, adapter):
        """Small self-contained state file for the stock shared configuration."""
        data = dict(
            time_h=float(self.time_h),
            state=self.state.tolist(),
            condition=asdict(self.condition),
            history=asdict(self.feed.history),
            bath_mM=dict(zip(BATH, self.feed.concentration, strict=True)),
            reference_pmol=dict(zip(NAMES, self.feed.reference, strict=True)),
            genome_pmol={str(k): v.tolist() for k, v in sorted(self.history.items())},
            genome_products_pmol=self.products,
            signature=fingerprint(adapter),
            policy=asdict(adapter.policy),
            cells=adapter.cell.well.initial_cells,
            volume_ml=adapter.cell.well.medium_ml,
        )
        if adapter.maturation is not None:
            data["cd98_retained"] = adapter.maturation.retained
        Path(path).write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")

    @classmethod
    def load(cls, path, *, adapter=None):
        v = json.loads(Path(path).read_text())
        if adapter is None:
            adapter = Adapter(
                shared_cell(v["cells"], v["volume_ml"]),
                Policy(**v["policy"]),
                cd98_retained=v.get("cd98_retained"),
            )
        if fingerprint(adapter) != v["signature"] or asdict(adapter.policy) != v["policy"]:
            raise ValueError("Incompatible HeLa configuration or packed-state layout")
        x = np.asarray(v["state"], dtype=float)
        if x.shape != adapter.initial.shape or not np.isfinite(x).all():
            raise ValueError("Incompatible restart state")
        cond = {
            k: tuple(map(tuple, a)) if isinstance(a, list) else a for k, a in v["condition"].items()
        }
        h = Feed(
            MediumHistory(**v["history"]),
            np.array([v["bath_mM"][k] for k in BATH]),
            np.array([v["reference_pmol"][k] for k in NAMES]),
        )
        history = {int(k): np.asarray(a, dtype=float) for k, a in v["genome_pmol"].items()}
        for k, a in history.items():
            if (
                adapter.solver.genome is None
                or k < 0
                or k >= adapter.solver.genome.ncol
                or a.shape != TASKS.shape
                or not np.isfinite(a).all()
            ):
                raise ValueError("Incompatible genome ledger")
        products = v["genome_products_pmol"]
        if any(
            adapter.solver.genome is None or k not in adapter.solver.genome.s.met or not isfinite(w)
            for k, w in products.items()
        ):
            raise ValueError("Incompatible genome products")
        return adapter, cls(float(v["time_h"]), x, Condition(**cond), h, history, products)


@dataclass(frozen=True)
class Sample:
    time_h: float
    state: np.ndarray
    inputs: Inputs


@dataclass(frozen=True)
class Segment:
    end: Culture
    samples: list[Sample]
    windows: list[Sample]
    evaluations: int

    def checkpoint(self, adapter, start, time_h):
        """Keep the accumulated release ledger at an accepted boundary."""
        if time_h == self.end.time_h:
            return self.end
        history = start.history.copy()
        products = start.products.copy()
        if start.time_h != self.windows[0].time_h or not np.array_equal(
            start.state, self.windows[0].state
        ):
            raise ValueError("Use this segment's starting culture")
        for window, end in zip(self.windows, [*self.windows[1:], self.end], strict=True):
            if window.time_h == time_h:
                return replace(
                    start, state=window.state, time_h=time_h, history=history, products=products
                )
            accepted(adapter, window, end.state, history, products)
        raise ValueError("Choose a planning boundary for an exact restart")


def accepted(adapter, window, state, history, products):
    """Only count final accepted extents, never a trial step or sample."""
    whole = window.inputs.resources.plan.genome
    if whole is not None:
        delta = (state[adapter.y.paths] - window.state[adapter.y.paths])[TASKS]
        for j, rates in whole.choices:
            history[j] = history.get(j, 0.0) + rates * delta
        for key, rates in whole.products.items():
            products[key] = products.get(key, 0.0) + float(rates @ delta)


def advance(
    adapter,
    start,
    until,
    *,
    interval=2.0,
    sample_h=1.0,
    include=(),
    ranges=False,
    rtol=2.0e-6,
):
    """Integrate an uninterrupted batch. Observations never trigger LP updates."""
    if not all(isfinite(a) and a > 0 for a in (interval, sample_h, rtol, until - start.time_h)):
        raise ValueError("Use a positive duration, tolerance and interval")
    if any(t < start.time_h or t > until or not isfinite(t) for t in include):
        raise ValueError("Additional observation outside the requested interval")
    grid = sorted(
        {round(t, 12) for t in np.arange(start.time_h, until, sample_h)}
        | set(include)
        | {float(until)}
    )
    t, x = start.time_h, start.state
    history = start.history.copy()
    products = start.products.copy()
    samples, windows, evaluations = [], [], 0
    while t < until - 1.0e-12:
        stop = min(round(t + interval, 12), until)
        if stop <= t:
            raise ValueError("Update interval too short to represent in hours")
        u = adapter.prepare(t, x, stop - t, start.condition, start.feed, ranges=ranges)
        windows.append(Sample(t, x, u))
        if not samples:
            samples.append(windows[-1])
        times = sorted({v for v in grid if t < v <= stop} | {stop})
        states, count = adapter.advance(x, t, times, u, rtol=rtol)
        # Integrate exactly the accepted extents. Failed trial steps,
        # observation times and a change of medium have no ledger effects.
        accepted(adapter, windows[-1], states[-1], history, products)
        evaluations += count
        samples.extend(Sample(h, z, u) for h, z in zip(times, states, strict=True) if h in grid)
        x, t = states[-1], stop
    return Segment(
        replace(start, time_h=t, state=x, history=history, products=products),
        samples,
        windows,
        evaluations,
    )
