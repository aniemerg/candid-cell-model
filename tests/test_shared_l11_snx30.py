import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l11_snx30 as s, l12_wash as w
from tests.test_shared_cell import amount, settled


def test_optional_sorting_route_uses_detached_tubules_and_retains_atg9a():
    pulse = sc.expanded.changing({d.filament: 1 * U}, label="Preload actin tracks")
    full = settled(pulse)
    other = settled(pulse.with_parameters({s.sorting.assist: 0 / (U * U * T)}, label="Parallel only"))
    attached = settled(pulse.with_parameters({w.scission.sensitivity: 0 / (U * T)}, label="No scission"))
    assert amount(full, w.detached, 4) > amount(attached, w.detached, 4) == 0
    for stock in (s.mobile, s.completed):
        assert amount(full, stock, 4) > amount(other, stock, 4) > 0
        assert amount(attached, stock, 4) == pytest.approx(amount(other, stock, 4))
    for result in (full, other, attached):
        for t in (0, 1, 2, 4):
            assert amount(result, s.pending, t) + amount(result, s.completed, t) == pytest.approx(1)
            assert amount(result, s.resident, t) + amount(result, s.mobile, t) == pytest.approx(1)
            assert amount(result, s.sorter, t) == pytest.approx(
                1 + amount(result, s.supply.produce.total, t) - amount(result, s.loss.degrade.total, t)
            )
