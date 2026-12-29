"""Check observable coupling in the example, never the truth of its invented numbers."""

from math import exp, sqrt

import pytest

from cellmodel import Approximate, Known, Quantity, Run, T, U, Unit, Unknown, unknown
from runs import ezh1 as ex


def number(answer: object, unit: Unit = U) -> float:
    assert isinstance(answer, (Approximate, Known))
    assert isinstance(answer.value, Quantity) and answer.value.unit == unit
    return float(answer.value.value)


def test_marking_reads_the_stock_that_assembly_changes() -> None:
    assert not ex.example.check()
    writers = {ex.assembly.assemble.key, ex.assembly.release.key}
    assert any(
        dep.via == ex.chromatin.methylate.key and dep.fact == ex.ezh1_prc2.key
        and set(dep.changed_by) == writers
        for dep in ex.model.dependencies()
    )
    result = ex.example.execute()
    assert result.status == "settled"
    # The starting inventory has free EZH1 but no assembled catalyst.
    assert number(result.rate(ex.assembly.assemble, at=0 * T), U / T) > 0
    assert number(result.rate(ex.chromatin.methylate, at=0 * T), U / T) == pytest.approx(0)
    assert number(result.rate(ex.chromatin.methylate, at=1 * T), U / T) > 0
    assert 0 < number(result.value(ex.marked, at=1 * T)) < number(result.value(ex.marked))


def test_assembly_changes_another_components_output_in_the_same_cell() -> None:
    # Both runs start with the same amounts. Only the upstream rule changes.
    baseline = ex.example
    blocked = baseline.with_parameters(
        {ex.assembly.association: 0 / (U * T)}, label="No new assembly"
    )
    assert baseline.model is blocked.model is ex.model
    assert set(baseline.difference(blocked)) == {ex.assembly.association.key}
    assert not blocked.check()
    active, off = baseline.execute(), blocked.execute()
    assert active.status == off.status == "settled"
    for at in (1 * T, 4 * T):
        assert number(active.value(ex.ezh1_prc2, at)) > number(off.value(ex.ezh1_prc2, at)) == 0
        assert number(active.value(ex.marked, at)) > number(off.value(ex.marked, at)) == 0

    # Move the same material into the assembled pool at the start. Marking
    # must respond to that pool even while new assembly remains disabled.
    preloaded = blocked.changing(
        {ex.free_ezh1: 0 * U, ex.partners: 0 * U, ex.ezh1_prc2: 1 * U},
        label="Already assembled, no new assembly",
    ).execute()
    assert preloaded.status == "settled"
    assert number(preloaded.value(ex.assembly.assemble.extent)) == 0
    assert number(preloaded.value(ex.marked, at=1 * T)) > 0


@pytest.mark.parametrize("absence", [ex.no_ezh1, ex.no_partners], ids=["ezh1", "partners"])
def test_both_inputs_are_required_for_new_assembly(absence: Run) -> None:
    assert len(ex.example.difference(absence)) == 1
    result = absence.execute()
    assert result.status == "settled"
    assert number(result.value(ex.assembly.assemble.extent)) == 0
    assert number(result.value(ex.ezh1_prc2)) == 0
    assert number(result.value(ex.marked)) == 0
    assert number(result.value(ex.unmarked)) == 4


def test_inactive_catalyst_still_assembles() -> None:
    assert set(ex.example.difference(ex.inactive)) == {ex.chromatin.activity.key}
    active, inactive = ex.example.execute(), ex.inactive.execute()
    assert active.status == inactive.status == "settled"
    assert number(inactive.value(ex.ezh1_prc2)) == pytest.approx(number(active.value(ex.ezh1_prc2)))
    assert number(inactive.value(ex.marked)) == 0
    # More sites get marked than there are units of EZH1. The catalyst is reused.
    assert number(active.value(ex.marked)) > 1


def test_release_and_marking_use_separate_accounts() -> None:
    plan = ex.example.changing(
        {ex.free_ezh1: 0 * U, ex.partners: 0 * U, ex.ezh1_prc2: 1 * U},
        label="Start assembled",
    )
    result = plan.execute()
    assert result.status == "settled"
    assert number(result.rate(ex.chromatin.methylate, at=0 * T), U / T) > 0
    assert number(result.value(ex.assembly.release.extent)) > 0
    assert number(result.value(ex.free_ezh1)) > 0
    assert number(result.value(ex.partners)) > 0
    assert number(result.value(ex.marked)) > 0


def test_conservation_with_unequal_pools_and_existing_marks() -> None:
    result = ex.example.changing(
        {ex.partners: 0.3 * U, ex.marked: 2 * U}, label="Limited partners"
    ).execute()
    assert result.status == "settled"
    for n in range(17):
        at = n / 4 * T
        bound = number(result.value(ex.ezh1_prc2, at))
        marked = number(result.value(ex.marked, at))
        assert 0 <= bound <= 0.3
        assert 2 <= marked <= 6
        assert number(result.value(ex.free_ezh1, at)) + bound == pytest.approx(1)
        assert number(result.value(ex.partners, at)) + bound == pytest.approx(0.3)
        assert number(result.value(ex.unmarked, at)) + marked == pytest.approx(6)
        made = number(result.value(ex.assembly.assemble.extent, at))
        lost = number(result.value(ex.assembly.release.extent, at))
        assert bound == pytest.approx(made - lost, abs=1e-9)
        assert marked == pytest.approx(2 + number(result.value(ex.chromatin.methylate.total, at)))


def test_no_release_matches_an_independent_time_course() -> None:
    # With unit starting pools and no release, free = 1/(1+t). Integrating
    # the bound fraction against the remaining sites gives the second check.
    result = ex.example.with_parameters(
        {ex.assembly.dissociation: 0 / T}, label="One-way assembly"
    ).execute()
    assert result.status == "settled"
    for t in (0.25, 1, 2, 4):
        assert number(result.value(ex.ezh1_prc2, t * T)) == pytest.approx(t / (1 + t), abs=1e-7)
        remaining = 4 * sqrt(1 + t) * exp(-t / 2)
        assert number(result.value(ex.unmarked, t * T)) == pytest.approx(remaining, abs=1e-7)


def test_missing_inventory_is_not_a_zero_inventory() -> None:
    result = ex.example.changing(
        {ex.free_ezh1: unknown("unreported", needs="initial EZH1 amount")},
        label="Unspecified inventory",
    ).execute()
    assert result.status == "open"
    for stock in (ex.ezh1_prc2, ex.marked):
        answer = result.value(stock)
        assert isinstance(answer, Unknown)
        assert ex.free_ezh1.key in answer.reason
