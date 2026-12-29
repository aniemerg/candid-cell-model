import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l07_h4 as h4, l07_sirt1 as eraser
from tests.test_shared_cell import amount, settled


def test_recovered_sites_support_more_writing_but_retain_less_acetylation() -> None:
    active = settled(sc.expanded)
    limited = settled(sc.expanded.changing({eraser.nad: 0 * U}, label="No H4 NAD+"))
    written = h4.writer.acetylate.total
    assert amount(active, written, 4) > amount(limited, written, 4)
    assert amount(active, h4.h4k16_ac, 4) < amount(limited, h4.h4k16_ac, 4)
    for result, supply in ((active, 1), (limited, 0)):
        for t in (0, 1, 2, 4):
            retained = amount(result, h4.h4k16_ac, t)
            removed = amount(result, eraser.acetyl_adpr, t)
            assert retained + amount(result, h4.h4k16_free, t) == pytest.approx(4)
            assert retained + removed == pytest.approx(amount(result, written, t))
            assert removed + amount(result, eraser.nad, t) == pytest.approx(supply)
            assert amount(result, eraser.nicotinamide, t) == pytest.approx(removed)
