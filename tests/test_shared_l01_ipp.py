import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l01_ipp as ipp, l12_myo1a as motor
from runs.contributions import l01_arp as arp
from tests.test_shared_cell import amount, settled


def test_adhesion_bridges_reduce_cortical_track_access_without_destroying_polymer() -> None:
    plan = sc.expanded.changing({d.filament: 1 * U, ipp.free: 0.5 * U}, label="IPP and F-actin")
    linked = settled(plan)
    unlinked = settled(plan.with_parameters(
        {ipp.adhesion.association: 0 / (U * U * T)}, label="No crosslinking",
    ))
    recruited = motor.exchange.recruit.total
    assert amount(linked, recruited, 4) < amount(unlinked, recruited, 4)
    assert amount(linked, ipp.adhesion.release.extent, 4) > 0
    for result in (linked, unlinked):
        for t in (0, 1, 2, 4):
            bridges = amount(result, ipp.bridged, t)
            assert bridges + amount(result, ipp.free, t) == pytest.approx(0.5)
            polymer = amount(result, d.filament, t) + 2 * bridges
            assert polymer == pytest.approx(
                1 + amount(result, d.growth.incorporate.total, t)
                + amount(result, arp.branching.addition.total, t)
                - amount(result, d.turnover.release.total, t)
            )
