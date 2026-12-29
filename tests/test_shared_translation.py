"""Follow a defined cytosolic cohort with new Pol II loading disabled."""

import pytest

from cellmodel import Result, T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import translation as tr
from tests.test_shared_cell import amount, settled


cohort = sc.expanded.changing(
    {ex.actb_mrna: 1 * U, ex.aldh2_mrna: 1 * U}, label="Two messages",
).with_parameters({ac.pausing.loading: 0 / T}, label="No new transcription")


@pytest.fixture(scope="module")
def both() -> Result:
    return settled(cohort)


def test_message_and_ribosome_balances(both: Result) -> None:
    for t in (0, 1, 2, 4):
        occupied = amount(both, tr.actb_engaged, t) + amount(both, tr.aldh2_engaged, t)
        assert amount(both, tr.free, t) + occupied == pytest.approx(1)
        for message, inactive, engaged, decay, translation in (
            (ex.actb_mrna, tr.actb_inactive, tr.actb_engaged, tr.actb_decay, tr.actb),
            (ex.aldh2_mrna, tr.aldh2_inactive, tr.aldh2_engaged, tr.aldh2_decay, tr.aldh2),
        ):
            lost = amount(both, decay.inactivate.total, t)
            assert amount(both, message, t) + lost == pytest.approx(1)
            cleared = amount(both, decay.clear.total, t)
            assert amount(both, inactive, t) + cleared == pytest.approx(lost)
            starts = amount(both, translation.initiate.total, t)
            finished = amount(both, translation.complete.extent, t)
            assert starts == pytest.approx(amount(both, engaged, t) + finished)


def test_inactivation_reduces_output_before_clearance(both: Result) -> None:
    retained = settled(cohort.with_parameters({tr.actb_decay.clearance: 0 / T}, label="Retain RNA"))
    stable = settled(cohort.with_parameters({tr.actb_decay.shortening: 0 / T}, label="Keep active"))
    assert amount(both, tr.actb_decay.clear.total, 4) > 0
    assert amount(retained, tr.actb_inactive, 4) > amount(both, tr.actb_inactive, 4) > 0
    assert amount(stable, tr.actb_inactive, 4) == 0
    assert amount(stable, ex.actb_mrna, 4) == pytest.approx(1)
    made = tr.actb.complete.extent
    assert amount(retained, made, 4) == pytest.approx(amount(both, made, 4))
    assert amount(stable, made, 4) > amount(both, made, 4) > 0


@pytest.mark.parametrize("message,product,other_product,translation,other", [
    (ex.actb_mrna, ex.actb_protein, ex.aldh2_precursor, tr.actb, tr.aldh2),
    (ex.aldh2_mrna, ex.aldh2_precursor, ex.actb_protein, tr.aldh2, tr.actb),
])
def test_competition_and_product_identity(both, message, product, other_product, translation, other):
    alone = settled(cohort.changing({message: 0 * U}, label="Competitor alone"))
    assert amount(alone, translation.complete.extent, 4) == 0
    assert amount(alone, product, 4) == 0 < amount(alone, other_product, 4)
    # One initial template supports repeated completions even with decay.
    made = amount(alone, other.complete.extent, 4)
    assert made > 1
    assert made > amount(both, other.complete.extent, 4) > 0
