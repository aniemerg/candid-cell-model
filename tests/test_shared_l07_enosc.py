"""An illustrative scarcity response with and without nascent RNA competition."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l07_enosc as e, l07_sl1 as r
from runs.contributions.l07_sirt1 import sirt1
from tests.test_shared_cell import amount, settled


def test_nascent_rna_limits_induced_silencing() -> None:
    induced = sc.expanded.with_parameters(
        {e.assembly.induction: 1 / (U * T)}, label="Induced eNoSC",
    )
    reference = settled(sc.expanded)
    feedback = settled(induced)
    insensitive = settled(induced.with_parameters(
        {e.assembly.competition: 0 / U}, label="No RNA competition",
    ))
    released = r.synthesis.release.extent
    assert amount(reference, released, 4) > amount(feedback, released, 4)
    assert amount(feedback, released, 4) > amount(insensitive, released, 4)
    for stock in (e.enosc, e.silent):
        assert amount(insensitive, stock, 4) > amount(feedback, stock, 4) > 0
    for result in (reference, feedback, insensitive):
        for t in (0, 1, 2, 4):
            active = amount(result, e.enosc, t)
            assert active + amount(result, e.scaffold, t) == pytest.approx(1)
            assert active + amount(result, sirt1, t) == pytest.approx(1)
            slots = (r.sl1_ready, r.pic, e.silent)
            assert sum(amount(result, s, t) for s in slots) == pytest.approx(1)
