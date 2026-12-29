"""Early U1 recognition competes across loci and follows precursor clearance."""

import pytest

from cellmodel import T, U
from runs.contributions import l04_u1 as u1, transcription as tx
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_early_assembly_and_exchange() -> None:
    plan = expanded.changing(
        {tx.actb.precursor: 1 * U, tx.aldh2.precursor: 1 * U}, label="Two precursor cohorts",
    )
    competing = settled(plan)
    single = settled(plan.with_parameters({u1.actb.capture: 0 / (U * T)}, label="No ACTB binding"))
    assert 0 < amount(competing, u1.aldh2_u1, 1) < amount(single, u1.aldh2_u1, 1)
    assert amount(competing, u1.actb.release.total, 1) > amount(competing, u1.actb_u1, 1) > 0
    for result in (competing, single):
        for t in (1, 2, 4):
            total = amount(result, u1.free_u1, t)
            for gene, part in ((tx.actb, u1.actb), (tx.aldh2, u1.aldh2)):
                occupied = amount(result, part.occupied, t)
                assert occupied <= amount(result, gene.precursor, t)
                assert occupied == pytest.approx(
                    amount(result, part.recognize.total, t) - amount(result, part.release.total, t)
                )
                total += occupied
            assert total == pytest.approx(1)
