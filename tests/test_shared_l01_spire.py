import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l01_arp as arp, l01_spire as sp, l11_myosin as myo
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_vesicular_spire_changes_myosin_traffic_via_the_shared_polymer_pool() -> None:
    plan = sc.expanded.changing({actb_protein: 1 * U, sp.free: 1 * U}, label="SPIRE2 and ACTB")
    enabled = settled(plan)
    silent = settled(plan.with_parameters(
        {sp.assembly.growth: 0 / (U * T)}, label="Dock without assembly",
    ))
    added = sp.assembly.incorporate.total
    moved = myo.traffic.inward.total
    assert amount(enabled, added, 4) > amount(silent, added, 4) == 0
    assert amount(enabled, sp.exchange.detach.total, 4) > 0
    assert amount(enabled, moved, 4) > amount(silent, moved, 4)
    for result in (enabled, silent):
        for t in (0, 1, 2, 4):
            assert amount(result, sp.free, t) + amount(result, sp.docked, t) == pytest.approx(1)
            assert amount(result, myo.membrane, t) + amount(result, myo.internal, t) == pytest.approx(1)
            assert amount(result, d.filament, t) == pytest.approx(
                amount(result, d.growth.incorporate.total, t) + amount(result, added, t)
                + amount(result, arp.branching.addition.total, t)
                - amount(result, d.turnover.release.total, t)
            )
