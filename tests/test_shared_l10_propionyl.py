import pytest

from cellmodel import U
from runs.contributions import l10_exchange as e, l10_propionyl as p, l10_respiration as r
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_carboxylation_competes_with_export_and_feeds_tca_entry():
    dose = expanded.changing({p.propionyl: 1 * U}, label="Propionyl pulse")
    active = settled(dose)
    absent = settled(dose.changing({p.pcc: 0 * U}, label="No active PCC"))
    assert amount(active, e.exchange.swap.extent, 4) < amount(absent, e.exchange.swap.extent, 4)
    assert amount(active, p.succinyl, 4) > amount(absent, p.succinyl, 4) == 0
    for t in (0, 1, 2, 4):
        fixed = amount(active, p.carboxylase.capture.extent, t)
        c4 = sum(amount(active, x, t) for x in (p.d_methylmalonyl, p.l_methylmalonyl, p.succinyl))
        assert c4 == pytest.approx(fixed)
        assert 3 * amount(active, p.propionyl, t) + amount(active, p.bicarbonate, t) + 4 * c4 == pytest.approx(4)
        exported = amount(active, e.exchange.swap.extent, t)
        synthesized = 3 * amount(active, r.synthase.rotate.extent, t)
        assert amount(active, e.atp_m, t) + exported + fixed == pytest.approx(3 + synthesized)
        assert amount(active, r.phosphate, t) + synthesized == pytest.approx(3 + fixed)
        assert amount(active, e.atp_m, t) + amount(active, e.adp_m, t) == pytest.approx(4)
