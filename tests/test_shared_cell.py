"""SC01 software controls for Q92800 and the CPX-2320 / CPX-2329 rosters.

The (0) multiplicities are unresolved. Shared supplies, 1:1:1 accounting and
the resulting effects are synthetic assumptions, not measured competition.
"""

import pytest

from cellmodel import Approximate, Known, Quantity, Record, Result, Run, Stock, T, U
from runs import ezh1 as ex
from runs import shared_cell as sc


def settled(plan: Run) -> Result:
    result = plan.execute()
    assert result.status == "settled", (plan.label, result.status)
    return result


def amount(result: Result, item: Stock | Record, t: float) -> float:
    answer = result.value(item, t * T)
    assert isinstance(answer, (Known, Approximate)), (item.key, t, answer)
    assert isinstance(answer.value, Quantity) and answer.value.unit == U
    value = float(answer.value.value)
    assert value >= 0, (item.key, t, value)
    return value


def test_second_writes_the_inputs_used_by_first() -> None:
    for fact, writer, reader in (
        (sc.shared, sc.assembly2.assemble, sc.assembly1.assemble),
        (sc.bound1, sc.assembly1.assemble, sc.mark1.methylate),
        (sc.unmarked, sc.mark2.methylate, sc.mark1.methylate),
    ):
        assert writer.key != reader.key
        assert any(
            d.fact == fact.key and d.via == reader.key and writer.key in d.changed_by
            for d in sc.model.dependencies()
        ), (writer.key, fact.key, reader.key)


def test_changing_only_second_supply_changes_first_output() -> None:
    assert sc.first_only.model is sc.second_only.model is sc.both.model is sc.model
    assert set(sc.both.difference(sc.first_only)) == {sc.free2.key}
    assert set(sc.both.difference(sc.second_only)) == {sc.free1.key}
    first, second, both = map(settled, (sc.first_only, sc.second_only, sc.both))
    m1, m2 = sc.mark1.methylate.total, sc.mark2.methylate.total
    for t in (1, 4):
        assert amount(first, m2, t) == amount(second, m1, t) == 0
        assert amount(second, m2, t) == pytest.approx(amount(second, sc.marked, t))
        assert amount(second, m2, t) > 0
        assert amount(both, m2, t) > 0
        for item in (sc.shared, sc.bound1, m1):
            assert 0 < amount(both, item, t) < amount(first, item, t), (item.key, t)


def test_first_alone_reproduces_pinned_example() -> None:
    old, first = settled(ex.example), settled(sc.first_only)
    # Synthetic software regression values printed by 774076e, rounded to four decimals.
    for time, expected in ((1, 0.5046), (2, 1.2160), (4, 2.3014)):
        assert amount(first, sc.marked, time) == pytest.approx(expected, abs=0.00005), time

    for t in (0, 0.25, 1, 2, 4):
        for original, current in (
            (ex.free_ezh1, sc.free1),
            (ex.partners, sc.shared),
            (ex.partners, sc.specific1),
            (ex.ezh1_prc2, sc.bound1),
            (ex.unmarked, sc.unmarked),
            (ex.marked, sc.marked),
        ):
            assert amount(first, current, t) == pytest.approx(
                amount(old, original, t), abs=1e-7
            ), (current.key, t)


def test_joint_inventory_charges_each_assembly_and_mark_once() -> None:
    both = settled(sc.both)
    for n in range(17):
        t = n / 4
        occupied = 0.0
        for assembly, free, specific, bound in (
            (sc.assembly1, sc.free1, sc.specific1, sc.bound1),
            (sc.assembly2, sc.free2, sc.specific2, sc.bound2),
        ):
            held = amount(both, bound, t)
            made = amount(both, assembly.assemble.extent, t)
            released = amount(both, assembly.release.extent, t)
            assert held == pytest.approx(made - released, abs=1e-9), (bound.key, t)
            for pool in (free, specific):
                assert amount(both, pool, t) + held == pytest.approx(1), (pool.key, t)
            occupied += held
        assert amount(both, sc.shared, t) + occupied == pytest.approx(1), t
        marked = amount(both, sc.marked, t)
        assert amount(both, sc.unmarked, t) + marked == pytest.approx(4), t
        total = sum(amount(both, mark.methylate.total, t) for mark in (sc.mark1, sc.mark2))
        assert marked == pytest.approx(total, abs=1e-9), t
