"""Synthetic accounting controls through the shared cell."""

import pytest

from cellmodel import Approximate, Known, Quantity, T, U, Unit
from runs import ezh1 as original
from runs import shared_cell as sc


def number(answer: object, unit: Unit = U) -> float:
    assert isinstance(answer, (Approximate, Known))
    assert isinstance(answer.value, Quantity) and answer.value.unit == unit
    return float(answer.value.value)


def test_matched_accessory_recovers_the_original_time_course() -> None:
    old = original.example.execute()
    new = sc.first_only.execute()
    assert old.status == new.status == "settled"
    pairs = (
        (sc.free1, original.free_ezh1),
        (sc.specific1, original.free_ezh1),
        (sc.shared, original.partners),
        (sc.bound1, original.ezh1_prc2),
        (sc.unmarked, original.unmarked),
        (sc.marked, original.marked),
    )
    for t in (0, 0.25, 1, 2, 4):
        for current, previous in pairs:
            expected = number(old.value(previous, t * T))
            assert number(new.value(current, t * T)) == pytest.approx(expected, abs=1e-7)


@pytest.mark.parametrize("supply", [0, 0.25, 2])
def test_accessory_limits_assembly_and_marking(supply: float) -> None:
    plan = sc.first_only.changing({sc.specific1: supply * U}, label="Vary accessory 1")
    assert set(plan.difference(sc.first_only)) == {sc.specific1.key}
    result = plan.execute()
    assert result.status == "settled"
    rate = number(result.rate(sc.assembly1.assemble, at=0 * T), U / T)
    assert rate == pytest.approx(min(1, supply))
    for t in (1, 2, 4):
        bound = number(result.value(sc.bound1, t * T))
        assert 0 <= bound <= min(1, supply)
        assert number(result.value(sc.specific1, t * T)) + bound == pytest.approx(supply)
    marked = number(result.value(sc.marked))
    if supply == 0:
        assert number(result.value(sc.assembly1.assemble.extent)) == marked == 0
    else:
        baseline = sc.first_only.execute()
        assert baseline.status == "settled"
        reference = number(baseline.value(sc.marked))
        if supply < 1:
            assert 0 < marked < reference
        else:
            assert marked == pytest.approx(reference)


def test_release_returns_each_accessory_and_the_common_material() -> None:
    plan = sc.both.changing(
        {
            sc.free1: 0 * U, sc.free2: 0 * U, sc.shared: 0 * U,
            sc.specific1: 0 * U, sc.specific2: 0 * U,
            sc.bound1: 0.25 * U, sc.bound2: 0.75 * U,
        },
        label="Unequal preassembled stocks",
    )
    result = plan.with_parameters(
        {sc.assembly1.association: 0 / (U * T), sc.assembly2.association: 0 / (U * T)},
        label="Release only",
    ).execute()
    assert result.status == "settled"
    for t in (1, 2, 4):
        at = t * T
        returned = 0.0
        for part, free, specific, bound, start in (
            (sc.assembly1, sc.free1, sc.specific1, sc.bound1, 0.25),
            (sc.assembly2, sc.free2, sc.specific2, sc.bound2, 0.75),
        ):
            assert number(result.value(part.assemble.extent, at)) == 0
            released = number(result.value(part.release.extent, at))
            assert 0 < released < start
            assert number(result.value(bound, at)) + released == pytest.approx(start)
            assert number(result.value(free, at)) == pytest.approx(released)
            assert number(result.value(specific, at)) == pytest.approx(released)
            returned += released
        assert number(result.value(sc.shared, at)) == pytest.approx(returned)
