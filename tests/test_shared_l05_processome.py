"""Test cleavage-dependent reuse of the Pol I cohort and spare large subunits."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l05_processome as p, l05_readiness as rd, l07_sl1 as pol
from runs.contributions import translation as tr
from tests.test_shared_cell import amount, settled


def test_cleavage_recycles_processome_and_supplies_translation() -> None:
    plan = sc.expanded.changing(
        {p.spare: 0.5 * U, ex.actb_mrna: 1 * U},
        label="Spare 60S and a supplied ACTB cohort",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new Pol II loading")
    active = settled(plan)
    blocked = settled(plan.with_parameters({p.processing.cleavage: 0 / T}, label="No A1 cut"))
    for result in (active, blocked):
        for t in (0, 1, 2, 4):
            def read(item):
                return amount(result, item, t)

            bound = read(p.pre) + read(p.post)
            assert read(p.available) + bound == pytest.approx(0.25)
            released = read(p.processing.release.extent)
            assert read(pol.synthesis.release.extent) == pytest.approx(
                read(pol.pre_rrna) + bound + released
            )
            assert read(p.remainder) == pytest.approx(released)
            added = read(p.supply.reserve.extent)
            assert read(p.immature) + read(p.mature) + added == pytest.approx(released)
            assert read(p.spare) + added == pytest.approx(0.5)
            assert read(tr.free) + read(rd.waiting) + read(tr.actb_engaged) == pytest.approx(1 + added)
    assert amount(blocked, p.pre, 4) > 0
    assert amount(active, p.supply.reserve.extent, 4) > amount(blocked, p.supply.reserve.extent, 4) == 0
    made = tr.actb.complete.extent
    assert amount(active, made, 4) > amount(blocked, made, 4) > 0
