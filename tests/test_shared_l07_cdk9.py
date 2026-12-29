import pytest

from cellmodel import U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions.l07_cdk9 import active_t2b
from runs.contributions.transcription import actb
from tests.test_shared_cell import amount, settled


def test_t2b_share_releases_more_pol_ii_and_increases_actb_output() -> None:
    normal = settled(sc.expanded)
    absent = settled(sc.expanded.changing({active_t2b: 0 * U}, label="Other forms only"))
    for item in (ac.elongation.release.total, ac.productive, actb.transcribe.total):
        assert amount(normal, item, 4) > amount(absent, item, 4) > 0
    for result, kinase in ((normal, 0.1), (absent, 0)):
        for t in (0, 2, 4):
            assert amount(result, active_t2b, t) == pytest.approx(kinase)
            assert sum(amount(result, s, t) for s in (ac.free, ac.paused, ac.productive)) == pytest.approx(1)
