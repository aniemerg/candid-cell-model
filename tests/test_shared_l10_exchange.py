import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l10_exchange as e
from runs.contributions.l10_pyruvate import pep
from runs.contributions.l10_respiration import synthase
from tests.test_shared_cell import amount, settled


def test_matrix_export_supports_cytosolic_demand():
    plan = sc.expanded.changing({pep: 0 * U}, label="No local ATP regeneration").with_parameters(
        {synthase.activity: 0 / (U * U * U * T)}, label="Initial ATP only",
    )
    supplied = settled(plan)
    isolated = settled(plan.with_parameters(
        {e.exchange.export_rate: 0 / (U * T)}, label="No exchange",
    ))
    for result in (supplied, isolated):
        for t in (0, 1, 2, 4):
            exported = amount(result, e.exchange.swap.extent, t)
            assert amount(result, e.atp_m, t) == pytest.approx(3 - exported)
            assert amount(result, e.adp_m, t) == pytest.approx(1 + exported)
            assert amount(result, e.atp_c, t) + amount(result, e.adp_c, t) == pytest.approx(3)
            assert amount(result, e.pump.hydrolyze.total, t) <= 1 + exported + 1e-8
    used = e.pump.hydrolyze.total
    assert amount(supplied, used, 4) > amount(isolated, used, 4) > 0


def test_no_export_without_counter_substrate():
    blocked = sc.expanded.changing(
        {e.adp_c: 0 * U, e.atp_c: 0 * U}, label="Empty cytosolic nucleotide cohort",
    )
    result = settled(blocked)
    assert amount(result, e.exchange.swap.extent, 4) == 0
    assert amount(result, e.pump.hydrolyze.total, 4) == 0
