"""The observation format can be tested without Process Bigraph installed."""

from __future__ import annotations

import json
from fractions import Fraction

import pytest

from cellmodel import (
    Alternatives,
    Approximate,
    Bounded,
    Diagnostic,
    Inapplicable,
    Inconsistent,
    IntervalTotal,
    Known,
    LostResolution,
    Severity,
    T,
    TransferRecord,
    U,
    Unknown,
    Unresolved,
    nothing,
)
from cellmodel._bigraph_codec import dumps, loads


def test_report_round_trip_preserves_distinctions() -> None:
    rate = Fraction(2**53 + 1, 3) * U / T
    finding = Diagnostic(
        "order", Severity.OPEN, ("marker",), "Who acts?", "Tie", "Priority", ("amount",), 2 * T
    )
    answers = {
        "event": Known((Fraction(1, 3) * T,)),
        "range": Bounded(0 * U, 1 * U),
        "method": Approximate(rate, "step doubling"),
        "choices": Alternatives[object](
            (("first", Known(nothing)), ("second", Unknown("missing", "name"))), "tie", True
        ),
        "inapplicable": Inapplicable("outside"),
        "inconsistent": Inconsistent(("one", "two")),
        "lost": LostResolution("net", "gross"),
        "unresolved": Unresolved("search"),
    }
    report = {"answers": answers, "findings": (finding,), "labels": ("first", "second")}
    assert loads(dumps(report)) == report
    assert loads(dumps(nothing)) is nothing
    assert loads(dumps(False)) is False
    assert loads(dumps(0)) == 0
    assert loads(dumps(None)) is None
    assert dumps(2**53 * U) != dumps((2**53 + 1) * U)


def test_completed_transfer_keeps_its_resolution() -> None:
    row = IntervalTotal("entire", -2 * U, since=0 * T, until=2 * T)
    route = TransferRecord("A", "B", (row,))
    found = loads(dumps(route))
    assert isinstance(found, TransferRecord)
    assert found == route
    assert found.change("A") == Known(2 * U)
    assert isinstance(found.total(since=1 * T), LostResolution)


def test_unsupported_values_and_malformed_payloads_are_rejected() -> None:
    for value in (object(), Known(1.5), {2: "answer"}, [1, 2]):
        with pytest.raises(TypeError):
            dumps(value)

    version, _ = json.loads(dumps(None))
    for body in (
        ["unknown", {}],
        ["Known", {"value": 0, "extra": 0}],
        ["Unknown", {"reason": "missing"}],
        ["severity", "other"],
        ["fraction", "1", "0"],
        ["nothing", None],
        1.5,
    ):
        with pytest.raises(ValueError):
            loads(json.dumps([version, body]))
    with pytest.raises(ValueError, match="version"):
        loads('["other",null]')
    with pytest.raises(ValueError, match="Duplicate"):
        loads(dumps({"x": 0}).replace('"x":0', '"x":1,"x":0'))
