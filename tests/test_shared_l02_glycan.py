import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l02_glycan as g, l10_exchange as e
from tests.test_shared_cell import amount, settled


def test_lipid_extension_supplies_udp_and_draws_on_pump_atp():
    pulse = sc.expanded.changing({g.lipid: 1 * U}, label="One acceptor cohort")
    active = settled(pulse)
    absent = settled(pulse.changing({g.dimer: 0 * U}, label="No active complex"))
    assert amount(active, g.ready, 4) > amount(absent, g.ready, 4) == 0
    assert amount(active, g.utp, 4) > amount(absent, g.utp, 4) == 0
    pump = e.pump.hydrolyze.total
    assert amount(active, pump, 4) < amount(absent, pump, 4)
    for result, enzyme in ((active, 1), (absent, 0)):
        for t in (0, 1, 4):
            def read(stock):
                return amount(result, stock, t)

            assert read(g.lipid) + read(g.ready) == pytest.approx(1)
            assert read(g.donor) + read(g.ready) == pytest.approx(1)
            assert read(g.donor) + read(g.udp) + read(g.utp) == pytest.approx(1)
            assert read(g.dimer) == enzyme and read(g.kinase) == 1
            assert read(e.atp_c) + read(e.adp_c) == pytest.approx(3)
