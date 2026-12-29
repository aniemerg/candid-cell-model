import pytest

from cellmodel import U
from runs.contributions import l10_exchange as e, l10_respiration as r
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_complex_iii_drives_phosphorylation_and_export():
    pulse = settled(expanded)
    low = settled(expanded.changing({r.active_iii: 0.25 * U}, label="Less complex III"))
    for result in (pulse, low):
        for t in (0, 1, 2, 4):
            pumped = amount(result, r.complex_iii.pump.extent, t)
            turns = amount(result, r.synthase.rotate.extent, t)
            exported = amount(result, e.exchange.swap.extent, t)
            assert amount(result, r.ubiquinol, t) + amount(result, r.ubiquinone, t) == pytest.approx(3)
            assert amount(result, r.reduced_c, t) + amount(result, r.oxidized_c, t) == pytest.approx(4)
            assert amount(result, r.gradient, t) + 8 * turns == pytest.approx(4 * pumped)
            assert amount(result, r.phosphate, t) + 3 * turns == pytest.approx(3)
            assert amount(result, e.atp_m, t) + exported == pytest.approx(3 + 3 * turns)
            assert amount(result, e.atp_m, t) + amount(result, e.adp_m, t) == pytest.approx(4)
            assert amount(result, r.active_iii, t) == amount(result, r.active_iii, 0)
    for output in (r.synthase.rotate.extent, e.exchange.swap.extent, e.pump.hydrolyze.total):
        assert amount(pulse, output, 4) > amount(low, output, 4) > 0
