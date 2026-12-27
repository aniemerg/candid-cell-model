"""A smooth stock can drop below zero and recover between two accepted steps."""
from fractions import Fraction

import pytest

pytest.importorskip("scipy")

from cellmodel import Approximate, Cell, Component, Stock, T, U, Unknown, accurate, compose, flow, reads_amount, run
from cellmodel.kinetics import METHODS, Trajectory, integrate


class Parabola(Component):
    source = "Synthetic arithmetic."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    x: Stock = reads_amount(U)
    clock = flow(source=a, target=x, rate=1 * U / T)
    drain = flow(source=b, target=a, rate=1 * U / T)
    supply = flow(source=a, target=b, rate=x * (2 / T))


def curve(method: str, minimum: Fraction, *, opening: Fraction = Fraction(10)) -> tuple[Trajectory, Stock]:
    """a(t) = opening - t², x(t) = t and b(t) = (t - 1/2)² + minimum."""
    cell = Cell("cell")
    p = cell.subject("p", "p")
    a, b, x = (cell.stock(p, k, U) for k in ("a", "b", "x"))
    component = Parabola(a=a, b=b, x=x)
    start = {a: opening * U, b: (Fraction(1, 4) + minimum) * U, x: 0 * U}
    plan = run(compose(cell, component), label="parabola", until=1 * T, start=start)
    return integrate(plan.solved_by(accurate(tolerance=Fraction(1, 10**11))), method=method), b


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("width", [Fraction(1, 32), Fraction(1, 10_000)])
def test_first_dip_stops_reports_even_after_the_stock_recovers(method: str, width: Fraction) -> None:
    result, b = curve(method, -width**2)
    assert result.status == "open"
    (finding,) = result.findings
    assert finding.code == "overdrawn-stock"
    assert finding.where == (b.key,)
    assert finding.at is not None
    assert float(finding.at.value) == pytest.approx(0.5 - float(width), abs=1e-6)
    assert isinstance(result.value(b, at=Fraction(1, 4) * T), Approximate)
    assert isinstance(result.value(b, at=Fraction(1, 2) * T), Unknown)
    assert isinstance(result.value(b), Unknown)


@pytest.mark.parametrize("method", METHODS)
def test_positive_minimum_does_not_stop_the_run(method: str) -> None:
    result, b = curve(method, Fraction(1, 10_000))
    assert result.status == "settled"
    minimum = result.value(b, at=Fraction(1, 2) * T)
    assert isinstance(minimum, Approximate)
    assert float(minimum.value.value) == pytest.approx(1e-4, abs=1e-8)


@pytest.mark.parametrize("method", METHODS)
def test_brief_dip_comes_before_a_different_stock_ends_negative(method: str) -> None:
    # b goes below zero near t=0.468 then recovers. a first runs out at t=0.6.
    result, b = curve(method, -Fraction(1, 1000), opening=Fraction(9, 25))
    (finding,) = result.findings
    assert finding.where == (b.key,)
    assert finding.at is not None
    assert float(finding.at.value) == pytest.approx(0.5 - 0.001**0.5, abs=1e-7)
