"""Compare cargo entry and carrier availability for the same initial ACTB."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations, l11_cargo as cargo, l11_myosin as motor, translation
from runs.contributions.l11_recycling import recycling
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_inward_traffic_supports_cargo_entry_without_spending_vesicles() -> None:
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="Preload ACTB").with_parameters(
        {translation.actb.loading: 0 / (U * T)}, label="Fixed ACTB cohort",
    )
    moving = settled(plan)
    stalled = settled(plan.with_parameters(
        {destinations.growth.addition: 0 / T}, label="No filament growth",
    ))
    uncoupled = settled(plan.with_parameters(
        {cargo.transport.capture: 0 / (U * T)}, label="No cargo capture",
    ))
    assert amount(stalled, motor.internal, 4) == amount(stalled, cargo.internalized, 4) == 0
    assert amount(uncoupled, cargo.internalized, 4) == 0
    assert 0 < amount(moving, cargo.internalized, 1) < amount(moving, cargo.internalized, 4)
    for t in (0, 1, 2, 4):
        assert amount(moving, motor.internal, t) == pytest.approx(amount(uncoupled, motor.internal, t))
        for result in (moving, stalled, uncoupled):
            entered = amount(result, cargo.internalized, t)
            returned = amount(result, recycling.restore.total, t)
            assert entered + returned == pytest.approx(amount(result, cargo.transport.uptake.total, t))
            assert entered + amount(result, cargo.surface, t) == pytest.approx(1)
            carriers = amount(result, motor.internal, t) + amount(result, motor.membrane, t)
            assert carriers == pytest.approx(1)
