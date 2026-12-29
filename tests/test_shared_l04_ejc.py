import pytest

from cellmodel import T, U
from runs import expression_inventory as ex, shared_cell as sc
from runs.contributions import l04_ejc as ejc
from tests.test_shared_cell import amount, settled


def test_message_competition_and_reader_return():
    # Vary starting demand without assuming either gene stops producing RNA.
    base = sc.expanded.changing({ex.aldh2_mrna: 1 * U}, label="ALDH2 pulse")
    both = base.changing({ex.actb_mrna: 2 * U}, label="Add ACTB pulse")
    trapped = both.with_parameters({ejc.actb.turnover: 0 / T}, label="Hold ACTB readers")
    single, mixed, held = map(settled, (base, both, trapped))
    assert amount(single, ejc.aldh2_bound, 1) > amount(mixed, ejc.aldh2_bound, 1) > 0
    assert amount(mixed, ejc.aldh2.engage.total, 4) > amount(held, ejc.aldh2.engage.total, 4)
    for result in (single, mixed, held):
        for t in (1, 4):
            total = amount(result, ejc.free, t)
            for part, stock in ((ejc.actb, ejc.actb_bound), (ejc.aldh2, ejc.aldh2_bound)):
                bound = amount(result, stock, t)
                assert bound == pytest.approx(
                    amount(result, part.engage.total, t) - amount(result, part.recycle.total, t)
                )
                total += bound
            assert total == pytest.approx(1)
