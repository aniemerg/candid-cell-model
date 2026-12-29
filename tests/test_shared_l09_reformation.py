import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l09_ferritin as f, l09_reformation as lys
from tests.test_shared_cell import amount, settled


def test_tubule_initiation_replenishes_capacity_for_ferritin_recovery():
    pulse = sc.expanded.changing({f.cages: 1 * U}, label="Ferritin pulse")
    cycling = settled(pulse)
    blocked = settled(pulse.with_parameters(
        {lys.reform.initiation: 0 / (U * T)}, label="No tubulation",
    ))
    assert amount(cycling, lys.ready, 4) > amount(blocked, lys.ready, 4)
    assert amount(cycling, lys.spent, 4) < amount(blocked, lys.spent, 4)
    assert amount(cycling, f.iron, 4) > amount(blocked, f.iron, 4)
    for result in (cycling, blocked):
        for t in (0, 1, 2, 4):
            returned = amount(result, lys.reform.return_slots.total, t)
            ready = amount(result, lys.ready, t)
            assert ready + amount(result, f.iron, t) == pytest.approx(1 + returned)
            pending = amount(result, lys.spent, t) + amount(result, lys.tubules, t)
            assert ready + pending == pytest.approx(1)
            assert amount(result, lys.machinery, t) == pytest.approx(1)
