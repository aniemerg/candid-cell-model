import pytest

from cellmodel import T, U
from runs import expression_inventory as ex, shared_cell as sc
from runs.contributions import destinations, l04_ejc as ejc, translation
from tests.test_shared_cell import amount, settled


def test_message_competition_and_reader_return():
    # Vary starting demand without assuming either gene stops producing RNA.
    # Keep downstream shared allocation away from an unresolved empty-pool
    # boundary in every arm. These synthetic product seeds are held fixed.
    base = sc.expanded.changing({
        ex.aldh2_mrna: 1 * U, ex.actb_protein: 1 * U, destinations.tetramer: 1 * U,
    }, label="ALDH2 pulse")
    both = base.changing({ex.actb_mrna: 2 * U}, label="Add ACTB pulse")
    trapped = both.with_parameters({translation.actb.loading: 0 / (U * T)}, label="Hold ACTB readers")
    single, mixed, held = map(settled, (base, both, trapped))
    assert amount(single, ejc.aldh2_bound, 1) > amount(mixed, ejc.aldh2_bound, 1) > 0
    assert amount(mixed, ejc.aldh2.engage.total, 4) > amount(held, ejc.aldh2.engage.total, 4)
    assert amount(held, ejc.actb.recycle.total, 4) == 0
    assert amount(mixed, ejc.actb.recycle.total, 4) > 0
    assert amount(held, ejc.actb_pair, 4) > amount(mixed, ejc.actb_pair, 4)
    for result in (single, mixed, held):
        for t in (1, 4):
            total = amount(result, ejc.free, t)
            for part, stock, pair in (
                (ejc.actb, ejc.actb_bound, ejc.actb_pair),
                (ejc.aldh2, ejc.aldh2_bound, ejc.aldh2_pair),
            ):
                bound = amount(result, stock, t)
                released = amount(result, part.disassemble.total, t)
                assert bound == pytest.approx(
                    amount(result, part.engage.total, t) - released
                )
                retained = amount(result, pair, t)
                assert retained == pytest.approx(released - amount(result, part.recycle.total, t))
                total += bound + retained
            assert total == pytest.approx(1)
