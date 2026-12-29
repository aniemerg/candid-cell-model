import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l07_pol3 as p
from tests.test_shared_cell import amount, settled


def test_shared_access_and_pol_iii_supply_determine_leader_removal() -> None:
    normal = settled(sc.expanded)
    scarce = settled(sc.expanded.changing({p.pol3g: 0.25 * U}, label="Less Pol III G"))
    closed = settled(sc.expanded.with_parameters({ac.opening.activity: 0 / (U * T)}, label="No access"))
    assert amount(normal, p.trimmed, 4) > amount(scarce, p.trimmed, 4) > amount(closed, p.trimmed, 4) == 0
    for result, supply in ((normal, 1), (scarce, 0.25)):
        for t in (0, 1, 2, 4):
            busy = amount(result, p.engaged, t)
            assert amount(result, p.pol3g, t) + busy == pytest.approx(supply)
            assert amount(result, p.template, t) + busy == pytest.approx(1)
            made = amount(result, p.writer.finish.extent, t)
            cut = amount(result, p.trimmed, t)
            assert amount(result, p.pre_trna, t) + cut == pytest.approx(made)
            assert amount(result, p.leader, t) == pytest.approx(cut)
