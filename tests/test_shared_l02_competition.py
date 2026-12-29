"""Isolate competition downstream of prefoldin capture."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l02_competition as other, l02_folding as f
from tests.test_shared_cell import amount, settled


def test_other_clients_delay_actb_handoff_and_filament_growth() -> None:
    # Start with one loaded prefoldin and no new messages in either run.
    plan = sc.expanded.changing(
        {f.on_pfd: 1 * U, f.pfd: 0 * U, f.cct: 1 * U}, label="ACTB on prefoldin",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new transcription")
    alone = settled(plan)
    crowded = settled(plan.changing({other.waiting: 3 * U}, label="Other CCT clients"))
    assert amount(crowded, other.occupied, 1) > 0
    assert amount(crowded, other.done, 4) > 0
    handoff = f.handling.handoff.extent
    assert 0 < amount(crowded, handoff, 1) < amount(alone, handoff, 1)
    assert 0 < amount(crowded, d.filament, 4) < amount(alone, d.filament, 4)
    for result, pulse in ((alone, 0), (crowded, 3)):
        for t in (0, 1, 2, 4):
            bound = amount(result, other.occupied, t)
            slots = bound + amount(result, f.on_cct, t) + amount(result, f.cct, t)
            cohort = bound + amount(result, other.waiting, t) + amount(result, other.done, t)
            assert slots == pytest.approx(1)
            assert cohort == pytest.approx(pulse)
