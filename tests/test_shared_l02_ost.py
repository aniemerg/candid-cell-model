import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l02_ost as o, l09_erad as e
from tests.test_shared_cell import amount, settled


def test_ost_b_cargo_competes_for_donor_before_erad():
    pulse = sc.expanded.changing({o.donor: 1 * U, o.client: 1 * U}, label="ERAD cohort")
    alone = settled(pulse)
    both = settled(pulse.changing({o.other: 1 * U}, label="Two cohorts"))
    committed = e.surveillance.commit.total
    assert amount(both, o.cargo, 4) > 0
    assert 0 < amount(both, committed, 4) < amount(alone, committed, 4)
    for result, extra in ((alone, 0), (both, 1)):
        for t in (0, 1, 4):
            def read(stock):
                return amount(result, stock, t)

            assert read(o.donor) + read(o.carrier) == pytest.approx(1)
            assert read(o.other) + read(o.cargo) == pytest.approx(extra)
            assert read(o.carrier) == pytest.approx(read(o.cargo) + read(o.tag.attach.extent))
            pending = read(o.client) + read(o.modified) + read(e.presented)
            assert pending + read(committed) == pytest.approx(1)
            assert read(o.ost) == read(o.edem) == 1
