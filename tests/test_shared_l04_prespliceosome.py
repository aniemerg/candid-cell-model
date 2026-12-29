"""The ATP-dependent subset draws on the same nucleotides as cytosolic work."""

import pytest

from cellmodel import T, U
from runs.contributions import l04_prespliceosome as a, l10_exchange as energy, transcription as tx
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_ddx46_remodels_only_committed_u2_and_redirects_atp() -> None:
    plan = expanded.changing(
        {tx.actb.precursor: 1 * U, tx.aldh2.precursor: 1 * U}, label="Two precursor pulses",
    )
    active = settled(plan)
    absent = settled(plan.changing({a.ddx46: 0 * U}, label="No active remodeler").with_parameters(
        {a.supply.rate: 0 * U / T}, label="No DDX46 or supply",
    ))
    empty = settled(plan.changing(
        {energy.atp_c: 0 * U, energy.adp_c: 0 * U}, label="No accessible adenine nucleotides",
    ))
    for part in (a.actb, a.aldh2):
        assert amount(empty, part.joint, 2) > 0 == amount(empty, part.engage.extent, 2)
        assert amount(absent, part.joint, 2) > 0 == amount(absent, part.marked, 2)
        for t in (1, 2, 4):
            marked = amount(active, part.marked, t)
            assert 0 < marked <= amount(active, part.joint, t)
            assert marked == pytest.approx(
                amount(active, part.engage.extent, t) - amount(active, part.clear.total, t)
            )
    pump = energy.pump.hydrolyze.total
    assert amount(active, pump, 4) < amount(absent, pump, 4)
    for result in (active, absent):
        for t in (1, 2, 4):
            assert amount(result, a.ddx46, t) == pytest.approx(
                amount(result, a.ddx46, 0) + amount(result, a.supply.produce.total, t)
                - amount(result, a.loss.degrade.total, t)
            )
            assert amount(result, energy.atp_c, t) + amount(result, energy.adp_c, t) == pytest.approx(3)
