"""Follow the H4 cohort downstream of shared reader recruitment."""

import pytest

from cellmodel import T, U
from runs import acetylation, shared_cell as sc
from runs.contributions import l07_h4 as h4
from runs.contributions.l07_nua4 import nua4_local
from tests.test_shared_cell import amount, settled


def test_local_nua4_drives_distinct_h4_sites() -> None:
    baseline = settled(sc.expanded)
    undocked = settled(sc.expanded.with_parameters(
        {acetylation.yeats4.association: 0 / (U * U * T)}, label="No YEATS4 docking",
    ))
    inactive = settled(sc.expanded.with_parameters(
        {h4.writer.activity: 0 / (U * T)}, label="H4 writing off",
    ))
    assert amount(baseline, nua4_local, 4) > amount(undocked, nua4_local, 4)
    assert amount(baseline, h4.h4k16_ac, 4) > amount(undocked, h4.h4k16_ac, 4)
    assert amount(inactive, h4.h4k16_ac, 4) == 0
    for t in (0, 1, 2, 4):
        for stock in (sc.acetylated, acetylation.yeats4_bound, nua4_local):
            assert amount(baseline, stock, t) == pytest.approx(amount(inactive, stock, t))
        for result in (baseline, undocked, inactive):
            marked = amount(result, h4.h4k16_ac, t)
            assert marked + amount(result, h4.h4k16_free, t) == pytest.approx(4)
            gross = amount(result, h4.writer.acetylate.total, t)
            assert marked <= gross + 1e-8
