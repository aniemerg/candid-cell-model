import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l01_arp as arp, l12_wash as w
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_wash_changes_tubule_separation_through_shared_branch_growth():
    plan = sc.expanded.changing(
        {actb_protein: 1 * U, arp.free: 1 * U, w.inhibited: 1 * U},
        label="Supply actin, Arp2/3 and inhibited endosomal WASH",
    )
    active = settled(plan)
    silent = settled(plan.with_parameters({w.wash.signal: 0 / T}, label="Keep VCA inhibited"))
    unproductive = settled(plan.with_parameters(
        {arp.branching.elongation: 0 / (U * T)}, label="Recruit without branch growth",
    ))
    assert amount(active, w.wash.stimulate.total, 4) > amount(silent, w.wash.stimulate.total, 4) == 0
    assert amount(unproductive, w.wash.stimulate.total, 4) > 0
    for item in (arp.branching.addition.total, w.detached):
        assert amount(active, item, 4) > amount(silent, item, 4) > amount(unproductive, item, 4)
    for result in (active, silent, unproductive):
        for t in (0, 1, 2, 4):
            for left, right in ((w.inhibited, w.exposed), (arp.free, arp.bound), (w.attached, w.detached)):
                assert amount(result, left, t) + amount(result, right, t) == pytest.approx(1)
