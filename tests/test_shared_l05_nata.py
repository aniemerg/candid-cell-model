"""Translate two client loads against the same finite donor and ACTB pools."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l01_naa80 as actin, l05_nata as n, translation as tr
from tests.test_shared_cell import amount, settled


def test_more_eligible_clients_draw_donor_and_compete_with_actb() -> None:
    cohort = sc.expanded.changing(
        {ex.actb_mrna: 1 * U, n.message: 0.25 * U, actin.substrate: 0.5 * U}, label="Small eligible cohort",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new Pol II loading")
    small = settled(cohort)
    demand = cohort.changing({n.message: 1 * U}, label="Larger eligible cohort")
    large = settled(demand)
    inactive = settled(demand.with_parameters({n.nata.activity: 0 / (U * T)}, label="No transfer"))
    for result in (small, large, inactive):
        for t in (0, 1, 2, 4):
            def read(item):
                return amount(result, item, t)

            assert read(n.active) + read(n.loss.degrade.total) == pytest.approx(
                0.25 + read(n.synthesis.produce.total)
            )
            assert read(n.acetyl_coa) + read(n.coa) == pytest.approx(1)
            assert read(n.coa) == pytest.approx(
                read(n.modified) + read(n.acetylated) + read(actin.processing.modify.extent)
            )
            clients = read(n.engaged) + read(n.modified)
            assert read(n.client.initiate.total) == pytest.approx(
                clients + read(n.plain) + read(n.acetylated)
            )
            assert read(tr.free) + read(tr.actb_engaged) + clients == pytest.approx(1)
    assert amount(large, n.acetylated, 4) > amount(small, n.acetylated, 4) > 0
    assert amount(large, n.acetyl_coa, 4) < amount(small, n.acetyl_coa, 4)
    assert amount(large, tr.actb.complete.extent, 4) < amount(small, tr.actb.complete.extent, 4)
    assert amount(inactive, n.acetylated, 4) == 0
    assert amount(inactive, n.acetyl_coa, 4) > amount(large, n.acetyl_coa, 4)
    # Identical completion rates isolate acetylation from ribosome occupancy.
    assert amount(inactive, tr.actb.complete.extent, 4) == pytest.approx(
        amount(large, tr.actb.complete.extent, 4)
    )
    modification = actin.processing.modify.extent
    assert amount(inactive, modification, 4) > amount(large, modification, 4) > 0
