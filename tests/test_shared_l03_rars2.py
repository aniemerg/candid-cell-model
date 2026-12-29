"""Compare ligase absence to limited carrier supply in the same matrix."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l03_mrps10 as m, l03_rars2 as r, l10_exchange as e
from tests.test_shared_cell import amount, settled


def test_charging_spends_matrix_atp_and_returns_carrier_after_elongation() -> None:
    plan = sc.expanded.changing(
        {m.message: 1 * U, r.arginine: 2 * U}, label="Supply MRPS10 message and arginine",
    )
    full = settled(plan)
    # Sensitivity only. Map the measured ratio assuming fixed tRNA-Leu.
    low = settled(plan.changing({r.free: 0.06 * U}, label="Small carrier pool"))
    off = settled(plan.changing({r.active: 0 * U}, label="No RARS2").with_parameters(
        {r.supply.rate: 0 * U / T}, label="No enzyme or replacement",
    ))
    assert 0 == amount(off, r.extended, 4) < amount(low, r.extended, 4) < amount(full, r.extended, 4)
    assert amount(full, m.peptide, 4) < amount(off, m.peptide, 4)
    assert amount(full, e.exchange.swap.extent, 4) < amount(off, e.exchange.swap.extent, 4)
    for result, carrier, enzyme in ((full, 1, 1), (low, 0.06, 1), (off, 1, 0)):
        for t in (0, 1, 2, 4):
            bound = amount(result, r.loaded, t)
            used = amount(result, r.extended, t)
            spent = amount(result, r.charging.charge.extent, t)
            net = amount(result, r.supply.produce.total, t) - amount(result, r.loss.degrade.total, t)
            assert amount(result, r.active, t) == pytest.approx(enzyme + net)
            assert amount(result, r.free, t) + bound == pytest.approx(carrier)
            assert amount(result, r.arginine, t) + bound + used == pytest.approx(2)
            assert amount(result, m.peptide, t) + used == pytest.approx(amount(result, m.synthesis.make.total, t))
            assert amount(result, r.amp, t) == pytest.approx(spent)
            assert amount(result, r.ppi, t) == pytest.approx(spent)
            assert amount(result, e.atp_m, t) + amount(result, e.adp_m, t) + spent == pytest.approx(4)
