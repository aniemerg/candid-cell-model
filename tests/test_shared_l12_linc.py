import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l12_linc as linc
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_filament_competes_with_finite_nuclear_anchors_for_if_plectin():
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="Supply extra actin")
    enriched = settled(plan)
    basal = settled(sc.expanded)
    limited = settled(plan.changing({linc.sun: 3 * U}, label="Half the SUN1 cohort"))
    assert amount(enriched, d.filament, 4) > amount(basal, d.filament, 4)
    assert amount(enriched, linc.on_actin, 4) > amount(basal, linc.on_actin, 4)
    assert amount(basal, linc.linked, 4) > amount(enriched, linc.linked, 4) > amount(limited, linc.linked, 4) > 0
    for result, supply in ((basal, 6), (enriched, 6), (limited, 3)):
        for t in (0, 1, 2, 4):
            links = amount(result, linc.linked, t)
            used = 6 * (links + amount(result, linc.nodes, t))
            assert amount(result, linc.sun, t) + used == pytest.approx(supply)
            assert amount(result, linc.syne, t) + used == pytest.approx(6)
            assert amount(result, linc.mobile, t) + amount(result, linc.on_actin, t) + links == pytest.approx(1)
