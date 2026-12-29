"""Separate ribosome competition, 16S modification and mt-LSU maturation."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l03_mrps10 as ss, l06_mterf4 as ls
from tests.test_shared_cell import amount, settled


def test_mterf4_competes_for_starts_and_opens_rna_for_mrm2():
    plan = sc.expanded.changing(
        {ls.message: 1 * U, ss.message: 1 * U}, label="Equal template pulses",
    )
    high = settled(plan)
    low = settled(plan.changing({ls.message: 0.2 * U}, label="Less MTERF4 template"))
    inactive = settled(plan.with_parameters(
        {ls.maturation.activity: 0 / (U * T)}, label="MRM2 structural role only",
    ))
    absent = settled(plan.changing({ls.mrm2: 0 * U}, label="Empty MRM2 pool").with_parameters(
        {ls.delivery.rate: 0 * U / T}, label="No MRM2",
    ))
    methylated = ls.maturation.methylate.total
    assert amount(low, ss.small, 4) > amount(high, ss.small, 4) > 0
    for item in (methylated, ls.mature_large):
        assert amount(high, item, 4) > amount(low, item, 4) > amount(absent, item, 4) == 0
    assert amount(absent, ls.exposed, 4) > amount(high, ls.exposed, 4)
    assert amount(inactive, methylated, 4) == 0
    assert amount(inactive, ls.mature_large, 4) == pytest.approx(amount(high, ls.mature_large, 4))

    for result in (high, low, inactive, absent):
        for t in (0, 1, 2, 4):
            def read(key):
                return amount(result, key, t)

            bound = read(ls.exposed) + read(ls.modified)
            assert read(ls.immature) + bound + read(ls.mature_large) == pytest.approx(1)
            assert read(methylated) == pytest.approx(
                read(ls.modified) + read(ls.maturation.marked_exit.extent)
            )
            assert read(ls.supply.complete.extent) == pytest.approx(
                read(ls.precursor) + read(ls.dimer) + bound + read(ls.loss.degrade.total)
            )
