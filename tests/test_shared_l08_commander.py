"""Isolate sorting from surface entry and vesicle motion."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l08_commander as cm, l11_cargo as cargo
from runs.contributions.l11_recycling import recycling
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_localization_restores_surface_cargo_and_allows_repeated_uptake():
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="Initial actin cohort")
    normal = settled(plan)
    mobile = settled(plan.with_parameters(
        {cm.commander.binding: 0 / (U * T)}, label="No Commander recruitment",
    ))
    for result in (normal, mobile):
        for t in (1, 2, 4):
            assert amount(result, cm.mobile, t) + amount(result, cm.localized, t) == pytest.approx(0.5)
            inside = amount(result, cargo.internalized, t)
            assert inside + amount(result, cargo.surface, t) == pytest.approx(1)
            assert inside + amount(result, recycling.restore.total, t) == pytest.approx(
                amount(result, cargo.transport.uptake.total, t)
            )
    for stock in (cm.localized, recycling.restore.total):
        assert amount(normal, stock, 4) > amount(mobile, stock, 4) == 0
    for stock in (cargo.surface, cargo.transport.uptake.total):
        assert amount(normal, stock, 4) > amount(mobile, stock, 4) > 0
    inward = cargo.transport.inward.total
    assert amount(normal, inward, 4) == pytest.approx(amount(mobile, inward, 4))
