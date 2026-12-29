"""A message pulse redistributes the same POLDIP3 stock via EJC engagement."""

import pytest

from cellmodel import U
from runs import expression_inventory as ex
from runs.contributions import l04_poldip3 as pool
from runs.contributions.destinations import tetramer
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_both_message_signals_recruit_and_recycle_poldip3() -> None:
    # The reference can include endogenous transcription.
    # Seed both downstream protein pools equally to avoid the solver's
    # undefined proportional allocation at an empty pool on first influx.
    base = expanded.changing({ex.actb_protein: 1 * U, tetramer: 1 * U}, label="Protein background")
    reference = settled(base)
    for message in (ex.actb_mrna, ex.aldh2_mrna):
        pulse = settled(base.changing({message: 1 * U}, label=message.key))
        assert amount(pulse, pool.recruited, 2) > amount(reference, pool.recruited, 2)
        for t in (1, 2, 4):
            available = amount(pulse, pool.free, t)
            recruited = amount(pulse, pool.recruited, t)
            entered = amount(pulse, pool.response.recruit.total, t)
            returned = amount(pulse, pool.response.release.total, t)
            assert entered > returned > 0
            assert recruited == pytest.approx(entered - returned)
            assert available + recruited == pytest.approx(1)
