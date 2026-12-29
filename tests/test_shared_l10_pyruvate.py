import pytest

from cellmodel import T, U
from runs.contributions import l10_exchange as e, l10_pyruvate as p
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_local_regeneration_spares_matrix_atp():
    local = settled(expanded)
    off = settled(expanded.with_parameters({
        p.kinase.activity: 0 / (U * T),
    }, label="No pyruvate kinase"))
    for result in (local, off):
        for t in (0, 1, 2, 4):
            regenerated = amount(result, p.kinase.transfer.extent, t)
            assert amount(result, p.pep, t) + regenerated == pytest.approx(2)
            assert amount(result, p.pyruvate, t) == pytest.approx(regenerated)
            assert amount(result, e.atp_c, t) + amount(result, e.adp_c, t) == pytest.approx(3)
    assert amount(local, p.pyruvate, 4) > amount(off, p.pyruvate, 4) == 0
    assert amount(local, e.atp_m, 4) > amount(off, e.atp_m, 4)
    work = e.pump.hydrolyze.total
    assert amount(local, work, 4) > amount(off, work, 4)
