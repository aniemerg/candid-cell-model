"""Four materials, one kind of kit, and all unused pieces accounted for."""

from fractions import Fraction

import pytest

from cellmodel import (
    Bounded, Component, Known, balance, compose, each, parameter, run, variable,
    whole_allocations,
)


class Inventory(Component):
    source = "Invented kit counts."
    total_a = parameter(3 * each)
    kits = variable(each, low=0)
    unused_a = variable(each, low=0)
    unused_b = variable(each, low=0)
    unused_c = variable(each, low=0)
    unused_d = variable(each, low=0)

    a = balance(2 * kits + unused_a, total_a)
    b = balance(kits + unused_b, 2 * each)
    c = balance(kits + unused_c, 2 * each)
    d = balance(kits + unused_d, 2 * each)


def test_default_solve_allows_fractional_kits() -> None:
    stock = Inventory()
    plan = run(compose(stock), label="three A")
    assert plan.solve(stock.kits) == Bounded(0 * each, Fraction(3, 2) * each)


@pytest.mark.parametrize(
    "total_a, counts, unused",
    [(3, (0, 1), (1, 1, 1, 1)), (4, (0, 1, 2), (0, 0, 0, 0))],
)
def test_whole_kits(
    total_a: int, counts: tuple[int, ...], unused: tuple[int, ...]
) -> None:
    stock = Inventory()
    plan = run(compose(stock), label="kits", parameters={stock.total_a: total_a * each})
    domains = {
        stock.kits: range(3),
        stock.unused_a: range(total_a + 1),
        stock.unused_b: range(3),
        stock.unused_c: range(3),
        stock.unused_d: range(3),
    }
    answer = whole_allocations(plan, domains)
    assert isinstance(answer, Known)
    allocations = answer.value
    assert allocations.counts(stock.kits) == counts
    assert len(allocations.rows) == len(counts)
    (fullest,) = allocations.for_count(stock.kits, max(counts))
    remaining = (stock.unused_a, stock.unused_b, stock.unused_c, stock.unused_d)
    assert tuple(fullest[item.key] for item in remaining) == tuple(n * each for n in unused)
    balances = (stock.a, stock.b, stock.c, stock.d)
    for row in allocations.rows:
        assert plan.residuals(row) == {eq.key: 0 * each for eq in balances}
