"""Finite questions where a continuous interval can lose the answer."""

from __future__ import annotations

from fractions import Fraction

import pytest

from cellmodel import (
    BalanceUnavailable,
    Bounded,
    Cell,
    Component,
    Inconsistent,
    Known,
    Run,
    U,
    UnitError,
    Unknown,
    Unresolved,
    balance,
    compose,
    each,
    reads_variable,
    run,
    unknown,
    variable,
    whole_allocations,
)


class Inventory(Component):
    free = reads_variable()
    left = reads_variable()
    right = reads_variable()
    account = balance(free + left + right, 4)


class Agreement(Component):
    left = reads_variable()
    right = reads_variable()
    equal = balance(left, right)


def inventory(*, shared: bool) -> Run:
    cell = Cell("store")
    free = cell.variable("free", low=0)
    left = cell.variable("left", low=1)
    right = cell.variable("right", low=1)
    account = Inventory(free=free, left=left, right=right)
    extra = (Agreement(left=left, right=right),) if shared else ()
    return run(compose(cell, account, *extra), label="four remaining")


def test_same_endpoints_but_only_one_account_can_leave_one_free() -> None:
    independent, shared = inventory(shared=False), inventory(shared=True)
    domains = {key: range(5) for key in ("free", "left", "right")}
    either = whole_allocations(independent, domains)
    equal = whole_allocations(shared, domains)
    assert isinstance(either, Known) and isinstance(equal, Known)
    assert either.value.counts("free") == (0, 1, 2)
    assert equal.value.counts("free") == (0, 2)
    assert len(either.value.rows) == 6
    assert len(equal.value.rows) == 2
    # Treating left and right as interchangeable is a choice for this display.
    assert {
        (int(row["free"].value), *sorted((int(row["left"].value), int(row["right"].value))))
        for row in either.value.rows
    } == {(0, 1, 3), (0, 2, 2), (1, 1, 2), (2, 1, 1)}
    assert either.value.for_count("free", 1) == (
        {"free": 1 * each, "left": 1 * each, "right": 2 * each},
        {"free": 1 * each, "left": 2 * each, "right": 1 * each},
    )
    assert equal.value.for_count("free", 1) == ()
    assert equal.value.for_count("free", 0) == (
        {"free": 0 * each, "left": 2 * each, "right": 2 * each},
    )
    assert equal.value.for_count("free", 2) == (
        {"free": 2 * each, "left": 1 * each, "right": 1 * each},
    )

    observed = {"free": 1 * each}
    assert shared.solve("free") == Bounded(0 * each, 2 * each)
    assert shared.solve("left", given=observed) == Known(Fraction(3, 2) * each)
    pairs = {"left": range(1, 5), "right": range(1, 5)}
    fixed = whole_allocations(independent, pairs, given=observed)
    assert isinstance(fixed, Known)
    assert fixed.value.rows == either.value.for_count("free", 1)
    assert isinstance(whole_allocations(shared, pairs, given=observed), Inconsistent)


class Store(Component):
    total = variable()
    a = variable(low=1)
    b = variable(low=1)
    free = variable(low=0)
    account = balance(a + b + free, total)


def test_two_required_allocations_in_a_closed_store() -> None:
    store = Store()
    plan = run(compose(store), label="closed store")
    choices = {store.a: range(5), store.b: range(5), store.free: range(5)}
    assert isinstance(whole_allocations(plan, choices), Unknown)
    assert isinstance(whole_allocations(plan, choices, given={store.total: 1 * each}), Inconsistent)
    three = whole_allocations(plan, choices, given={store.total: 3 * each})
    four = whole_allocations(plan, choices, given={store.total: 4 * each})
    assert isinstance(three, Known) and isinstance(four, Known)
    assert len(three.value.rows) == 3 and len(four.value.rows) == 6
    assert three.value.counts(store.free) == (0, 1)
    assert four.value.counts(store.free) == (0, 1, 2)
    assert four.value.for_count(store.free, 2) == (
        {
            store.total.key: 4 * each,
            store.free.key: 2 * each,
            store.a.key: 1 * each,
            store.b.key: 1 * each,
        },
    )


class Packs(Component):
    singles = variable()
    pairs = variable()
    total = variable(start=5)
    stock = balance(singles + 2 * pairs, total)


def test_parity_changes_with_the_total_and_no_rows_are_inferred_from_extremes() -> None:
    packs = Packs()
    plan = run(compose(packs), label="pairing")
    choices = {packs.singles: range(6), packs.pairs: range(3)}
    odd = whole_allocations(plan, choices)
    even = whole_allocations(plan, choices, given={packs.total: 4 * each})
    assert isinstance(odd, Known) and isinstance(even, Known)
    assert odd.value.counts(packs.singles) == (1, 3, 5)
    assert even.value.counts(packs.singles) == (0, 2, 4)
    assert odd.value.for_count(packs.singles, 2) == ()
    assert plan.state()[packs.total.key] == 5 * each


class Conditional(Component):
    switch = variable()
    x = variable()
    target = variable()
    active = balance(x, target, during=switch > 0)


def test_guards_are_rechecked_and_a_missing_input_never_yields_a_partial_list() -> None:
    part = Conditional()
    plan = run(compose(part), label="conditional", start={part.target: unknown("unmeasured")})
    choices = {part.switch: range(2), part.x: range(2)}
    missing_guard = whole_allocations(plan, {part.x: range(2)})
    assert isinstance(missing_guard, Unknown) and missing_guard.needs == part.switch.key
    missing_target = whole_allocations(plan, choices)
    assert isinstance(missing_target, Unknown) and missing_target.needs == part.target.key
    with pytest.raises(BalanceUnavailable) as error:
        plan.residuals({part.x: 0 * each})
    assert error.value.missing == (part.switch.key,)
    inactive = whole_allocations(plan, {part.switch: range(1), part.x: range(2)})
    assert isinstance(inactive, Known) and inactive.value.counts(part.x) == (0, 1)
    both = whole_allocations(plan, choices, given={part.target: 1 * each})
    assert isinstance(both, Known)
    assert len(both.value.for_count(part.switch, 0)) == 2
    assert len(both.value.for_count(part.switch, 1)) == 1


def test_undefined_arithmetic_with_all_inputs_present_stays_unresolved() -> None:
    class Ratio(Component):
        x = variable()
        inverse = balance(1 / x, 1)

    ratio = Ratio()
    plan = run(compose(ratio), label="reciprocal")
    assert isinstance(whole_allocations(plan, {ratio.x: range(1, -1, -1)}), Unresolved)
    assert isinstance(whole_allocations(plan, {ratio.x: range(1, 3)}), Known)


def test_nonlinear_balance_can_be_checked_at_concrete_counts() -> None:
    class Grid(Component):
        width = variable()
        height = variable()
        area = balance(width * height, 6)

    grid = Grid()
    plan = run(compose(grid), label="rectangles")
    assert isinstance(plan.solve(grid.width), Unresolved)
    answer = whole_allocations(plan, {grid.width: range(7), grid.height: range(7)})
    assert isinstance(answer, Known)
    assert answer.value.counts(grid.width) == (1, 2, 3, 6)
    assert len(answer.value.rows) == 4


def test_domain_and_declared_bounds_both_apply() -> None:
    cell = Cell("store")
    stock = cell.variable("stock", low=Fraction(1, 2), high=Fraction(7, 2))
    plan = run(compose(cell), label="bounded")
    answer = whole_allocations(plan, {stock: range(5, -1, -2)})
    assert isinstance(answer, Known) and answer.value.counts(stock) == (1, 3)
    assert isinstance(whole_allocations(plan, {stock: range(0)}), Inconsistent)
    assert isinstance(whole_allocations(plan, {}, given={stock: 4 * each}), Inconsistent)


def test_opening_values_keep_their_units_bounds_and_divisibility() -> None:
    class Opening(Component):
        x = variable()
        y = variable(start=Fraction(1, 2), high=1)
        account = balance(x + 2 * y, 3)

    part = Opening()
    plan = run(compose(part), label="one count and one continuous input")
    answer = whole_allocations(plan, {part.x: range(4)})
    assert isinstance(answer, Known) and answer.value.counts(part.x) == (2,)
    outside = run(compose(part), label="outside", start={part.y: 2 * each})
    assert isinstance(whole_allocations(outside, {part.x: range(4)}), Inconsistent)
    assert isinstance(whole_allocations(outside, {part.x: range(4), part.y: range(2)}), Known)


def test_search_budget_is_checked_before_materializing_candidates() -> None:
    plan = inventory(shared=False)
    domains = {key: range(5) for key in ("free", "left", "right")}
    assert isinstance(whole_allocations(plan, domains, max_candidates=125), Known)
    assert isinstance(whole_allocations(plan, domains, max_candidates=124), Unresolved)
    assert isinstance(whole_allocations(plan, {"free": range(10**50)}), Unresolved)
    empty = {"free": range(10**50), "left": range(0)}
    assert isinstance(whole_allocations(plan, empty, max_candidates=1), Inconsistent)


def test_invalid_inputs_are_distinct_from_a_valid_question_with_no_solution() -> None:
    cell = Cell("store")
    stock = cell.variable("stock")
    mass = cell.variable("mass", U)
    bad_bound = cell.variable("units", low=2 * U)
    plan = run(compose(cell), label="invalid inputs")
    with pytest.raises(ValueError, match="declared variable"):
        whole_allocations(plan, {"typo": range(3)})
    with pytest.raises(ValueError, match="each"):
        whole_allocations(plan, {mass: range(3)})
    with pytest.raises(UnitError):
        whole_allocations(plan, {bad_bound: range(3)})
    with pytest.raises(ValueError, match="twice"):
        whole_allocations(plan, {stock: range(3)}, given={"stock": 1 * each})
    with pytest.raises(ValueError, match="negative"):
        whole_allocations(plan, {stock: range(1, -2, -1)})
    with pytest.raises(ValueError, match="positive"):
        whole_allocations(plan, {stock: range(3)}, max_candidates=0)
    for bad in (1 * U, Fraction(1, 2) * each, -1 * each):
        with pytest.raises(ValueError):
            whole_allocations(plan, {}, given={stock: bad})
