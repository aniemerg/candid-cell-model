import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l09_erad as er, l09_turnover as p
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_membrane_commitment_competes_for_cytosolic_processing():
    plan = sc.expanded.changing(
        {er.presented: 2 * U, actb_protein: 1 * U}, label="Two client cohorts",
    ).with_parameters({p.capture.eligibility: 1 * U / U}, label="Soluble proxy on")
    normal = settled(plan)
    absent = settled(plan.changing({er.active: 0 * U}, label="No competent complex"))
    assert amount(normal, er.products, 4) > amount(absent, er.products, 4) == 0
    assert amount(absent, p.actb_products, 4) > amount(normal, p.actb_products, 4) > 0
    for result, enzyme in ((normal, 1), (absent, 0)):
        for t in (0, 1, 2, 4):
            assert amount(result, er.active, t) == pytest.approx(enzyme)
            committed = amount(result, er.surveillance.commit.total, t)
            assert amount(result, er.presented, t) + committed == pytest.approx(2)
            cargo = (er.extracted, er.occupied, er.products)
            assert sum(amount(result, s, t) for s in cargo) == pytest.approx(committed)
            slots = (p.free, p.actb_bound, er.occupied)
            assert sum(amount(result, s, t) for s in slots) == pytest.approx(0.5)
