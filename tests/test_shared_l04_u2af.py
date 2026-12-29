import pytest

from cellmodel import T, U
from runs.contributions import l04_u2af as af, transcription as tx
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_recognition_competes_for_recruitment_and_retains_both_factors():
    plan = expanded.changing(
        {tx.actb.precursor: 1 * U, tx.aldh2.precursor: 1 * U}, label="Both precursor pulses",
    )
    both = settled(plan)
    other = settled(plan.with_parameters({af.actb.binding: 0 / (U * T)}, label="ALDH2 recognition only"))
    assert amount(both, af.actb_u2, 1) > amount(other, af.actb_u2, 1) == 0
    recruited = af.aldh2_loading.recruit.extent
    assert amount(other, recruited, 4) > amount(both, recruited, 4) > 0
    for result in (both, other):
        for t in (1, 4):
            joint = amount(result, af.actb_u2, t) + amount(result, af.aldh2_u2, t)
            waiting = amount(result, af.actb_u2af, t) + amount(result, af.aldh2_u2af, t)
            assert amount(result, af.free_u2, t) + joint == pytest.approx(1)
            assert amount(result, af.free_u2af, t) + waiting + joint == pytest.approx(1)
