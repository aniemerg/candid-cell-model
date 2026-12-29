"""Illustrative competition between preloaded cytosolic cohorts."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, translation as tr
from runs.contributions import l09_precursor as p, l09_turnover as a
from runs.expression_inventory import actb_protein, aldh2_precursor
from tests.test_shared_cell import amount, settled


def test_competing_cargo_spares_precursor_for_matrix_assembly() -> None:
    cohort = sc.expanded.changing(
        {actb_protein: 1 * U, aldh2_precursor: 1 * U}, label="Two preloaded cohorts",
    ).with_parameters(
        {tr.actb.loading: 0 / (U * T), tr.aldh2.loading: 0 / (U * T)},
        label="No additional translation",
    )
    eligible = cohort.with_parameters({p.capture.eligibility: 1 * U / U}, label="Precursor eligible")
    baseline = settled(cohort)
    alone = settled(eligible)
    both = settled(eligible.with_parameters({a.capture.eligibility: 0.5 * U / U}, label="Both eligible"))

    assert amount(both, a.actb_bound, 1) > amount(alone, a.actb_bound, 1) == 0
    assert amount(alone, p.precursor_products, 4) > amount(both, p.precursor_products, 4) > 0
    for output in (d.transport.deliver.total, d.tetramer):
        assert amount(baseline, output, 4) > amount(both, output, 4) > amount(alone, output, 4)

    for result in (baseline, alone, both):
        for t in (0, 1, 2, 4):
            capacity = sum(amount(result, s, t) for s in (a.free, a.actb_bound, p.precursor_bound))
            assert capacity == pytest.approx(amount(result, a.free, 0))
            precursor = (aldh2_precursor, p.precursor_bound, p.precursor_products, d.subunit)
            total = sum(amount(result, s, t) for s in precursor) + 4 * amount(result, d.tetramer, t)
            assert total == pytest.approx(1)
            actin = (actb_protein, d.filament, a.actb_bound, a.actb_products)
            assert sum(amount(result, s, t) for s in actin) == pytest.approx(1)
