"""Isolate the proposed motor contribution to vesicle localization."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l12_myo1a as motor, l12_vesicles as ves
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_cortical_motor_increases_localization_without_spending_vesicles() -> None:
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="Supply actin monomers")
    rule = ves.localization
    recruited = settled(plan)
    dispersed = settled(plan.with_parameters(
        {motor.exchange.capture: 0 / (U * T)}, label="Disable motor recruitment",
    ))
    uncoupled = settled(plan.with_parameters(
        {rule.enhancement: 0 / (U * T)}, label="Motor-independent localization",
    ))
    assert amount(recruited, motor.cortical, 4) > amount(dispersed, motor.cortical, 4)
    assert amount(recruited, motor.cortical, 4) == pytest.approx(amount(uncoupled, motor.cortical, 4))
    assert amount(recruited, ves.peripheral, 4) > amount(dispersed, ves.peripheral, 4) > 0
    assert amount(dispersed, ves.peripheral, 4) == pytest.approx(amount(uncoupled, ves.peripheral, 4))
    for result in (recruited, dispersed, uncoupled):
        assert amount(result, rule.disperse.total, 4) > 0
        for t in (0, 1, 2, 4):
            localized = amount(result, ves.peripheral, t)
            assert localized + amount(result, ves.dispersed, t) == pytest.approx(1)
            arrivals = amount(result, rule.localize.total, t)
            assert localized == pytest.approx(arrivals - amount(result, rule.disperse.total, t))
