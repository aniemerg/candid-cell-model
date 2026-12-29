import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l01_arp as arp, l01_wash as wash
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_exposed_wash_recruits_shared_arp_and_increases_branch_growth() -> None:
    plan = sc.expanded.changing(
        {actb_protein: 1 * U, arp.free: 1 * U}, label="Supply ACTB and Arp2/3",
    )
    active = settled(plan)
    inhibited = settled(plan.with_parameters({wash.activation.signal: 0 / T}, label="Closed WASH"))
    captured = wash.recruitment.recruit.total
    growth = arp.branching.addition.total
    assert amount(active, wash.activation.reclose.total, 4) > 0
    assert amount(active, captured, 4) > amount(inhibited, captured, 4) == 0
    assert amount(active, arp.bound, 4) > amount(inhibited, arp.bound, 4)
    assert amount(active, growth, 4) > amount(inhibited, growth, 4)
    assert amount(active, d.filament, 4) > amount(inhibited, d.filament, 4)
    for result in (active, inhibited):
        for t in (0, 1, 2, 4):
            assert amount(result, wash.closed, t) + amount(result, wash.exposed, t) == pytest.approx(0.5)
            assert amount(result, arp.free, t) + amount(result, arp.bound, t) == pytest.approx(1)
