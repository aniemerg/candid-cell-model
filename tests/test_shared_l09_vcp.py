import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l09_turnover as p, l09_vcp as v
from tests.test_shared_cell import amount, settled


def test_extraction_changes_proteasome_occupancy_and_output():
    pulse = sc.expanded.changing({v.attached: 0.25 * U}, label="Complex-associated cohort")
    fast = settled(pulse)
    slow = settled(pulse.with_parameters(
        {v.extraction.relative: v.without_faf1 * U / U}, label="Borrowed basal processing ratio",
    ))
    declining = settled(pulse.with_parameters({v.supply.rate: 0 * U / T}, label="No motor supply"))
    assert amount(fast, v.occupied, 1) > amount(slow, v.occupied, 1) > 0
    assert amount(fast, v.products, 4) > amount(declining, v.products, 4) > amount(slow, v.products, 4) > 0
    assert amount(declining, v.motor, 4) < amount(fast, v.motor, 4)
    for result in (fast, slow, declining):
        for t in (0, 1, 2, 4):
            extracted = amount(result, v.extraction.extract.extent, t)
            assert amount(result, v.attached, t) + extracted == pytest.approx(0.25)
            cargo = (v.released, v.occupied, v.products)
            assert sum(amount(result, s, t) for s in cargo) == pytest.approx(extracted)
            assert amount(result, p.free, t) + amount(result, v.occupied, t) == pytest.approx(0.5)
            made = amount(result, v.supply.produce.total, t)
            lost = amount(result, v.loss.degrade.total, t)
            assert amount(result, v.motor, t) == pytest.approx(1 + made - lost)
