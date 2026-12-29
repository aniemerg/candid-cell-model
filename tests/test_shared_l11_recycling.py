"""A returning cargo molecule can contribute to cumulative uptake again."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l11_cargo as cargo, translation
from runs.contributions.l11_recycling import recycling
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_return_increases_uptake_while_lowering_retention() -> None:
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="Preload ACTB").with_parameters(
        {translation.actb.loading: 0 / (U * T)}, label="Fixed ACTB cohort",
    )
    reusable = settled(plan)
    trapped = settled(plan.with_parameters({recycling.rate: 0 / T}, label="No cargo return"))
    uptake = cargo.transport.uptake.total
    assert amount(reusable, uptake, 4) > amount(trapped, uptake, 4) > 0
    assert 0 < amount(reusable, cargo.internalized, 4) < amount(trapped, cargo.internalized, 4)
    assert amount(reusable, recycling.restore.total, 4) > amount(trapped, recycling.restore.total, 4) == 0
    for result in (reusable, trapped):
        for t in (0, 1, 2, 4):
            inside = amount(result, cargo.internalized, t)
            assert inside + amount(result, cargo.surface, t) == pytest.approx(1)
            assert inside + amount(result, recycling.restore.total, t) == pytest.approx(
                amount(result, uptake, t)
            )
