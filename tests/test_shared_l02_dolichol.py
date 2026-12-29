import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l02_dolichol as d, l02_glycan as g
from tests.test_shared_cell import amount, settled


def test_dds_replacement_sustains_second_transfer():
    pulse = sc.expanded.changing({d.fpp: 1 * U, d.ipp: 16 * U}, label="One chain equivalent")
    maintained = settled(pulse)
    declining = settled(pulse.with_parameters({d.supply.rate: 0 * U / T}, label="No new synthase"))
    assert 0 < amount(declining, g.ready, 4) < amount(maintained, g.ready, 4)
    for result in (maintained, declining):
        for t in (0, 1, 4):
            def read(stock):
                return amount(result, stock, t)

            made = read(d.extension.extend.extent)
            assert read(d.fpp) + made == pytest.approx(1)
            assert read(d.ipp) + read(d.ppi) == pytest.approx(16)
            assert read(d.ppi) == pytest.approx(16 * made)
            assert read(d.chain) + read(d.dol_p) + read(g.lipid) + read(g.ready) == pytest.approx(made)
            assert read(g.donor) + read(g.lipid) + 2 * read(g.ready) == pytest.approx(1)
            assert read(g.donor) + read(d.ump) + read(g.udp) + read(g.utp) == pytest.approx(1)
            assert read(d.dds) + read(d.loss.degrade.total) == pytest.approx(1 + read(d.supply.produce.total))
