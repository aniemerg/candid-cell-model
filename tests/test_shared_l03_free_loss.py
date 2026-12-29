"""Track a pulse of free matrix ALDH2 with no new translation."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l03_free_loss as loss, translation
from tests.test_shared_cell import amount, settled


def test_free_loss_competes_with_assembly():
    plan = sc.expanded.changing(
        {d.subunit: 4 * U}, label="Preload four matrix subunits",
    ).with_parameters({translation.aldh2.loading: 0 / (U * T)}, label="No ALDH2 starts")
    control = settled(plan)
    challenged = settled(plan.changing({loss.challenge: 1 * U}, label="Free subunit loss"))
    assembled = d.assembly.assemble.extent
    assert amount(control, loss.retired, 4) == 0 < amount(challenged, loss.retired, 4)
    assert 0 < amount(challenged, assembled, 4) < amount(control, assembled, 4)
    for result in (control, challenged):
        for t in (0, 1, 2, 4):
            available = amount(result, d.subunit, t) + 4 * amount(result, d.tetramer, t)
            assert available + amount(result, loss.retired, t) == pytest.approx(4)
