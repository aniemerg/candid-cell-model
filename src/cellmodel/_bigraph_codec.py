"""Versioned observations for a Process Bigraph string store.

Only trusted local jobs produce these values. Keep the wire vocabulary closed.
No model, callback or Python import path travels with a report.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import fields
from fractions import Fraction
from typing import Any

from cellmodel.answers import (
    Alternatives,
    Approximate,
    Bounded,
    Inapplicable,
    Inconsistent,
    Known,
    LostResolution,
    Unknown,
    Unresolved,
)
from cellmodel.description import nothing
from cellmodel.intervals import IntervalTotal, TransferRecord
from cellmodel.model import Diagnostic, Severity
from cellmodel.units import Quantity, Unit

_VERSION = "cellmodel.observations.1"
_RECORDS: dict[str, type[Any]] = {
    cls.__name__: cls
    for cls in (
        Known, Bounded, Unknown, Alternatives, Approximate, Inconsistent, Inapplicable,
        Unresolved, LostResolution, Diagnostic, Unit, Quantity, IntervalTotal, TransferRecord,
    )
}


def _encode(value: object) -> object:
    if value is None or type(value) in (str, int, bool):
        return value
    if value is nothing:
        return ["nothing"]
    if type(value) is Fraction:
        return ["fraction", str(value.numerator), str(value.denominator)]
    if type(value) is Severity:
        return ["severity", value.value]
    if type(value) is tuple:
        return ["tuple", *map(_encode, value)]
    if isinstance(value, Mapping):
        if any(type(k) is not str for k in value):
            raise TypeError("Observation keys must be strings.")
        return {k: _encode(v) for k, v in value.items()}
    name = type(value).__name__
    if _RECORDS.get(name) is not type(value):
        raise TypeError(f"Unsupported observation type {name}.")
    return [name, {f.name: _encode(getattr(value, f.name)) for f in fields(_RECORDS[name])}]


def _decode(value: object) -> object:
    if value is None or type(value) in (str, int, bool):
        return value
    if isinstance(value, dict):
        return {k: _decode(v) for k, v in value.items()}
    match value:
        case ["nothing"]:
            return nothing
        case ["fraction", str(n), str(d)] if int(d) > 0:
            return Fraction(int(n), int(d))
        case ["severity", str(level)]:
            return Severity(level)
        case ["tuple", *items]:
            return tuple(map(_decode, items))
        case [str(tag), dict(data)] if tag in _RECORDS:
            cls = _RECORDS[tag]
            if data.keys() != {f.name for f in fields(cls)}:
                raise ValueError(f"Unexpected fields for {tag}.")
            return cls(**{k: _decode(v) for k, v in data.items()})
    raise ValueError("Unknown or malformed observation.")


def dumps(value: object) -> str:
    """Write an observation without converting exact quantities to floats."""
    return json.dumps([_VERSION, _encode(value)], sort_keys=True, separators=(",", ":"))


def _unique(items: list[tuple[str, object]]) -> dict[str, object]:
    data = dict(items)
    if len(data) != len(items):
        raise ValueError("Duplicate observation key.")
    return data


def loads(payload: str) -> object:
    """Read an observation produced by this version of the adapter."""
    match json.loads(payload, object_pairs_hook=_unique):
        case [version, body] if version == _VERSION:
            return _decode(body)
    raise ValueError("Unknown observation format or version.")
