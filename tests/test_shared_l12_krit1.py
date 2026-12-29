import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l12_krit1 as k
from tests.test_shared_cell import amount, settled


def test_icap_partition_relieves_talin_competition():
    plan = sc.expanded.changing(
        {s: 1 * U for s in (d.filament, k.icap, k.krit, k.tail, k.talin)}, label="Supply partners",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    biased = settled(plan)
    equal = settled(plan.with_parameters({k.competition.krit_off: 1 / T}, label="Equal affinities"))
    absent = settled(plan.changing({k.krit: 0 * U}, label="Without KRIT1"))
    for item in (k.pair, k.attached):
        assert amount(biased, item, 4) > amount(equal, item, 4) > amount(absent, item, 4)
    assert amount(biased, k.blocked, 4) < amount(absent, k.blocked, 4)
    for result in (biased, equal, absent):
        for t in (0, 1, 2, 4):
            complexed = amount(result, k.pair, t)
            blocked = amount(result, k.blocked, t)
            attached = amount(result, k.attached, t)
            assert amount(result, k.krit, t) + complexed == pytest.approx(0 if result is absent else 1)
            assert amount(result, k.icap, t) + complexed + blocked == pytest.approx(1)
            assert amount(result, k.tail, t) + attached + blocked == pytest.approx(1)
            assert amount(result, k.talin, t) + attached == pytest.approx(1)
