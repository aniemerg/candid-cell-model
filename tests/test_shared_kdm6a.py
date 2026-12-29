"""Test the enzyme pool, its fluxes and downstream behavior in the shared cell."""

from math import exp

import pytest

from cellmodel import Result, T, U
from runs import expression_inventory as ex, methylation as m, shared_cell as sc
from runs.contributions import translation
from runs.protein_turnover import check_owners, degradation, synthesis
from tests.test_shared_cell import amount, settled


@pytest.fixture(scope="module")
def courses() -> tuple[Result, Result, Result]:
    control, inactive, depleting = sc.kdm6a_comparison()
    assert control.status == inactive.status == depleting.status == "settled"
    assert control.run.start == inactive.run.start == depleting.run.start
    assert set(control.run.difference(inactive.run)) == {m.eraser.activity.key}
    assert set(control.run.difference(depleting.run)) == {m.kdm6a_supply.rate.key}
    return control, inactive, depleting


def test_enzyme_balance_and_reference_rate(courses: tuple[Result, Result, Result]) -> None:
    control, inactive, depleting = courses
    initial = amount(control, sc.marked, 0)
    assert initial > 0
    for t in (0, 1, 2, 4):
        for result in courses:
            enzyme = amount(result, m.kdm6a, t)
            made = amount(result, m.kdm6a_supply.produce.total, t)
            lost = amount(result, m.kdm6a_loss.degrade.total, t)
            assert enzyme == pytest.approx(1 + made - lost)
            assert made == pytest.approx(0 if result is depleting else 0.25 * t)
            assert amount(result, sc.marked, t) + amount(result, m.eraser.erase.total, t) == pytest.approx(initial)
            sites = sum(amount(result, k, t) for k in (sc.marked, sc.unmarked, sc.acetylated))
            assert sites == pytest.approx(4)
        assert amount(control, m.kdm6a, t) == pytest.approx(1)
        assert amount(inactive, m.kdm6a, t) == pytest.approx(1)
        assert amount(inactive, sc.marked, t) == pytest.approx(initial)
        # Closed-form controls for continuous rates. Allow for 0.01 T steps.
        assert amount(control, sc.marked, t) == pytest.approx(initial * exp(-0.3 * t), rel=0.003)
        remaining = exp(-0.25 * t)
        assert amount(depleting, m.kdm6a, t) == pytest.approx(remaining, rel=0.002)
        expected = initial * exp(-0.3 * (1 - remaining) / 0.25)
        assert amount(depleting, sc.marked, t) == pytest.approx(expected, rel=0.003)


def test_stopping_synthesis_has_a_delayed_effect(courses: tuple[Result, Result, Result]) -> None:
    control, inactive, depleting = courses
    for t in (1, 2, 4):
        assert 0 < amount(depleting, m.kdm6a, t) < amount(depleting, m.kdm6a, t - 1)
        assert amount(depleting, sc.marked, t) < amount(depleting, sc.marked, t - 1)
        assert amount(control, sc.marked, t) < amount(depleting, sc.marked, t) < amount(inactive, sc.marked, t)
    reader = m.cdyl2_bound
    assert amount(control, reader, 4) < amount(depleting, reader, 4) < amount(inactive, reader, 4)


def test_enzyme_required_and_not_consumed(courses: tuple[Result, Result, Result]) -> None:
    control, inactive, depleting = courses
    absent = settled(depleting.run.changing({m.kdm6a: 0 * U}, label="No enzyme or synthesis"))
    stable = settled(depleting.run.with_parameters({m.kdm6a_loss.rate: 0 / T}, label="No turnover"))
    assert amount(absent, m.eraser.erase.total, 4) == 0
    assert amount(absent, sc.marked, 4) == pytest.approx(amount(inactive, sc.marked, 4))
    assert amount(stable, m.kdm6a, 4) == pytest.approx(1)
    assert amount(stable, m.eraser.erase.total, 4) == pytest.approx(amount(control, m.eraser.erase.total, 4))


def test_translation_can_share_a_product_with_loss_but_not_second_supply() -> None:
    product = ex.actb_protein
    supply = synthesis(product, 2 * U / T, source="Test supply")
    loss = degradation(product, 0.6 / T, source="Test loss")
    check_owners((translation.actb, loss))
    check_owners((m.kdm6a_supply, m.kdm6a_loss, supply, loss))
    with pytest.raises(ValueError, match="Duplicate synthesis"):
        check_owners((translation.actb, supply))
    with pytest.raises(ValueError, match="Duplicate degradation"):
        check_owners((loss, degradation(product, 1 / T, source="Second removal")))
    with pytest.raises(ValueError, match="U/T"):
        synthesis(product, 1 / T, source="Wrong unit")
    with pytest.raises(ValueError, match="1/T"):
        degradation(product, 1 * U / T, source="Wrong unit")
