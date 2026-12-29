"""Start from unassembled stocks and follow both subunits through export."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l08_assembly as ca, l08_export as export
from runs.contributions import transcription as tx, translation as tr
from tests.test_shared_cell import amount, settled


def test_nxt1_supply_enables_export_and_translation():
    plan = sc.expanded.changing({
        export.free: 0 * U, ca.nxf5: 3 * U, ca.nxt1: 2 * U,
        tx.actb.mature: 0.3 * U, tx.aldh2.mature: 0.2 * U,
    }, label="Unassembled carriers").with_parameters(
        {ac.pausing.loading: 0 / T}, label="Initial messages only",
    )
    both = settled(plan)
    missing = settled(plan.changing({ca.nxt1: 0 * U}, label="NXF5 alone"))
    for t in (0, 1, 2, 4):
        carriers = amount(both, export.free, t) + amount(both, export.returning, t)
        made = amount(both, ca.assembly.assemble.extent, t)
        released = amount(both, ca.assembly.release.extent, t)
        assert carriers == pytest.approx(made - released)
        exported = amount(both, tx.actb.export.total, t) + amount(both, tx.aldh2.export.total, t)
        assert amount(both, export.carriers.depart.total, t) == pytest.approx(exported)
        held = amount(both, ca.dimer, t) + 2 * carriers
        assert amount(both, ca.nxf5, t) + held == pytest.approx(3)
        assert amount(both, ca.nxt1, t) + held == pytest.approx(2)
    assert amount(both, ca.assembly.release.extent, 4) > 0
    assert amount(both, ca.assembly.split.extent, 4) > 0
    assert amount(missing, ca.assembly.assemble.extent, 4) == 0
    assert amount(missing, export.returning, 4) == 0 < amount(both, export.returning, 4)
    for message in (tr.actb, tr.aldh2):
        assert amount(missing, message.complete.extent, 4) == 0
        assert amount(both, message.complete.extent, 4) > 0
