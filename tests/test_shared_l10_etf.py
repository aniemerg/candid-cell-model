"""Does ETF turnover feed respiratory complex III and ATP synthesis?"""

import pytest

from cellmodel import U
from runs.contributions import l10_etf as e, l10_respiration as r
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_quinone_reduction_recycles_etf():
    pulse = settled(expanded)
    trapped = settled(expanded.changing({e.etfdh: 0 * U}, label="No active ETF-QO"))
    for output in (e.octenoyl, r.complex_iii.pump.extent, r.synthase.rotate.extent):
        assert amount(pulse, output, 4) > amount(trapped, output, 4) > 0
    assert amount(trapped, e.reductase.deliver.extent, 4) == 0
    for result in (pulse, trapped):
        for t in (0, 1, 2, 4):
            accepted = amount(result, e.acceptor.accept.extent, t)
            delivered = amount(result, e.reductase.deliver.extent, t)
            radical = amount(result, e.radical, t)
            assert radical + amount(result, e.oxidized, t) == pytest.approx(2)
            assert radical + 2 * delivered == pytest.approx(2 * accepted)
            assert amount(result, e.octanoyl, t) + accepted == pytest.approx(2)
            assert amount(result, e.octenoyl, t) == pytest.approx(accepted)
            assert amount(result, r.ubiquinol, t) + amount(result, r.ubiquinone, t) == pytest.approx(3)
