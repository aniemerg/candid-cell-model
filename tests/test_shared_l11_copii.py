"""Follow newly made protein through the same cell with two COPII supplies."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l11_cargo as cargo, l11_copii as c
from tests.test_shared_cell import amount, settled


def test_coat_reuse_limits_surface_delivery_and_subsequent_uptake():
    pulse = sc.expanded.changing(
        {c.er: 2 * U, cargo.surface: 0 * U, d.filament: 1 * U}, label="ER pulse only",
    )
    full = settled(pulse)
    scarce = settled(pulse.changing({c.free: 0.25 * U}, label="Quarter coat supply"))
    for record in (c.export.deliver.total, c.delivery.expose.total, cargo.transport.uptake.total):
        assert amount(full, record, 4) > amount(scarce, record, 4) > 0
    for result, supply in ((full, 1), (scarce, 0.25)):
        assert amount(result, c.export.uncoat.extent, 4) > supply
        for t in (0, 1, 2, 4):
            assert amount(result, c.free, t) + amount(result, c.loaded, t) == pytest.approx(supply)
            distal = amount(result, cargo.surface, t) + amount(result, cargo.internalized, t)
            assert distal == pytest.approx(amount(result, c.delivery.expose.total, t))
            assert distal + amount(result, c.golgi, t) == pytest.approx(
                amount(result, c.export.deliver.total, t)
            )
            assert amount(result, c.export.uncoat.extent, t) == pytest.approx(
                amount(result, c.export.deliver.total, t) + amount(result, c.outbound, t)
            )
            upstream = sum(amount(result, stock, t) for stock in (c.er, c.loaded, c.outbound, c.golgi))
            assert upstream + distal == pytest.approx(2)
