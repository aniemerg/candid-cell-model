"""Rates chosen by an objective: exact answers, the ranges it leaves, and a culture that runs on them.

Chapter 10 asks that an objective be published with its feasible set and its
tie policy, and that whatever it does not settle stays a range. The network
here is invented, in the manner of a textbook core metabolism: a cell that can
burn a sugar or ferment it, with air and the sugar supply as its limits.
"""

from __future__ import annotations

import random
from fractions import Fraction

import pytest

from cellmodel import (
    Approximate,
    Bounded,
    Cell,
    Component,
    ExecutionRefused,
    Inconsistent,
    Known,
    Quantity,
    Severity,
    Stock,
    Unknown,
    Unresolved,
    Variable,
    balance,
    compose,
    derive,
    each,
    external,
    flow,
    law,
    least,
    most,
    objective,
    parameter,
    reads_amount,
    reads_variable,
    run,
    unit,
    variable,
)
from cellmodel.linear import Free, _Region, determined
from cellmodel.model import Run
from cellmodel.units import time_unit

mmol, g, h = unit("mmol"), unit("g"), time_unit("h")
flux = mmol / (g * h)


class Metabolism(Component):
    """Per gram of cells. Sugar is split, then burned with air or fermented to an acid."""

    source = "Invented."
    sugar_outside: Stock = reads_amount(mmol)
    carrier_a = variable(flux, low=0, high=8)
    carrier_b = variable(flux, low=0, high=8)
    unused = variable(flux, low=0)
    oxygen = variable(flux, low=0, high=12)
    split = variable(flux, low=0)
    burn = variable(flux, low=0)
    ferment = variable(flux, low=0)
    upkeep = variable(flux, low=5)
    growth = variable(each / h, low=0)
    carbon_needed = parameter(4 * mmol / g)
    energy_needed = parameter(40 * mmol / g)
    fastest = parameter(11 * flux)
    half = parameter(1 * mmol)
    supply = balance(carrier_a + carrier_b + unused, fastest * sugar_outside / (half + sugar_outside))
    sugar = balance(carrier_a + carrier_b, split)
    pyruvate = balance(2 * split, burn + ferment + growth * carbon_needed)
    air = balance(oxygen, 3 * burn)
    energy = balance(2 * split + 12 * burn, upkeep + growth * energy_needed)


class Fastest(Component):
    source = "Invented."
    growth: Variable = reads_variable(each / h)
    aim = objective(most(growth))


class Thrifty(Component):
    """Grow as fast as possible. Among the ways to do that, use the second carrier least."""

    source = "Invented."
    growth: Variable = reads_variable(each / h)
    carrier_b: Variable = reads_variable(flux)
    aim = objective(most(growth), least(carrier_b))


class Culture(Component):
    source = "Invented."
    sugar: Stock = reads_amount(mmol)
    mass: Stock = reads_amount(g)
    acid: Stock = reads_amount(mmol)
    split: Variable = reads_variable(flux)
    ferment: Variable = reads_variable(flux)
    growth: Variable = reads_variable(each / h)
    eat = flow(source=sugar, target=external("eaten"), rate=split * mass)
    grow = flow(source=external("made"), target=mass, rate=growth * mass)
    spill = flow(source=external("fermented"), target=acid, rate=ferment * mass)


def flask() -> tuple[Cell, Stock, Stock, Stock]:
    cell = Cell("flask")
    medium, cells = cell.subject("medium", "medium"), cell.subject("cells", "cells")
    return (
        cell,
        cell.stock(medium, "sugar", mmol),
        cell.stock(medium, "acid", mmol),
        cell.stock(cells, "mass", g),
    )


def still(*aims: type[Component]) -> tuple[Run, Metabolism]:
    """The network with 10 mmol of sugar outside, which supplies exactly 10 mmol/g·h. No clock."""
    cell, sugar, _, _ = flask()
    made = Metabolism(sugar_outside=sugar)
    parts: list[Component] = [made]
    for aim in aims:
        wanted = {"growth": made.growth, "carrier_b": made.carrier_b}
        parts.append(aim(**{k: v for k, v in wanted.items() if k in aim.__annotations__}))
    return run(compose(cell, *parts), label="still", start={sugar: 10 * mmol}), made


def q(value: Fraction | int, of: object = flux) -> Quantity:
    return Quantity(Fraction(value), of)  # type: ignore[arg-type]


def test_with_no_objective_every_rate_has_a_range() -> None:
    """Several unknowns stay free. The range of each is found exactly, where it was unresolved before."""
    plan, m = still()
    assert plan.solve(m.growth) == Bounded(q(0, each / h), q(Fraction(63, 40), each / h))
    assert plan.solve(m.split) == Bounded(q(Fraction(5, 26)), q(10))
    assert plan.solve(m.upkeep) == Bounded(q(5), q(68))
    assert plan.solve(m.carrier_a) == Bounded(q(0), q(8))


def test_an_objective_pins_what_it_can_and_keeps_the_rest_as_a_range() -> None:
    plan, m = still(Fastest)
    assert plan.solve(m.growth) == Known(q(Fraction(63, 40), each / h))
    assert plan.solve(m.ferment) == Known(q(Fraction(97, 10)))
    assert plan.solve(m.oxygen) == Known(q(12))
    assert plan.solve(m.upkeep) == Known(q(5))
    # Ten units of sugar come in. Either carrier can bring between two and eight of them.
    assert plan.solve(m.carrier_a + m.carrier_b) == Known(q(10))
    assert plan.solve(m.carrier_a) == Bounded(q(2), q(8))
    assert plan.solve(m.carrier_b) == Bounded(q(2), q(8))


def test_a_later_aim_is_the_tie_policy() -> None:
    plan, m = still(Thrifty)
    assert plan.solve(m.growth) == Known(q(Fraction(63, 40), each / h))
    assert plan.solve(m.carrier_a) == Known(q(8))
    assert plan.solve(m.carrier_b) == Known(q(2))
    assert "objective  aim: most metabolism.growth, then least metabolism.carrier_b" in plan.model.describe()


def test_two_objectives_with_no_order_choose_nothing() -> None:
    plan, m = still(Fastest, Thrifty)
    answer = plan.solve(m.growth)
    assert isinstance(answer, Unknown)
    assert answer.reason == "Nothing says which of fastest.aim and thrifty.aim comes first."
    (finding,) = [d for d in plan.check() if d.code == "unordered-objectives"]
    assert finding.severity is Severity.OPEN
    assert finding.where == ("fastest.aim", "thrifty.aim")


class Unlimited(Component):
    source = "Invented."
    x = variable(low=0)
    y = variable(low=0, high=3)
    z = variable(low=0)
    tie = balance(x, y + z)
    aim = objective(most(x))


def test_an_aim_that_nothing_limits_is_said_to_be_unlimited() -> None:
    made = Unlimited()
    answer = run(compose(made), label="unlimited").solve(made.y)
    assert answer == Unknown(
        "Nothing limits how large unlimited.x can be.",
        "A bound on an unknown it reads, or one more balance.",
    )


class Cramped(Component):
    source = "Invented."
    x = variable(low=0, high=2)
    y = variable(low=0, high=2)
    z = variable(low=0, high=2)
    all_of_it = balance(x + y + z, 7)


def test_bounds_that_cannot_hold_with_the_balances_are_inconsistent() -> None:
    made = Cramped()
    plan = run(compose(made), label="cramped")
    assert plan.solve(made.x) == Inconsistent(("cramped.all_of_it",))
    assert plan.solve(made.x + made.y + made.z) == Inconsistent(("cramped.all_of_it",))
    assert [d.code for d in plan.check()] == ["conflicting-balances"]


def test_pinned_value_outside_bounds_is_refused_at_start() -> None:
    class Fixed(Component):
        x = variable(low=0, high=1)
        fixed = balance(x, 2)
        aim = objective(most(x))

    made = Fixed()
    plan = run(compose(made), label="outside", until=1 * h)
    assert isinstance(plan.solve(made.x), Inconsistent)
    assert [d.code for d in plan.check()] == ["conflicting-balances"]
    with pytest.raises(ExecutionRefused, match="conflicting-balances"):
        plan.execute()


def test_every_evaluation_checks_the_bounds_of_pinned_values() -> None:
    free = [Free("x", each, 0 * each, 1 * each)]
    assert determined({"fix": lambda v: v["x"] - 2 * each}, free) == Inconsistent(("fix",))
    assert determined({"fix": lambda v: v["x"] - 1 * each}, free) == {"x": 1 * each}

    class Moving(Component):
        counter = variable(start=0)
        tick = law(of=counter, rate=1 * each / h)
        x = variable(low=0, high=1)
        fix = balance(x, counter)
        aim = objective(most(x))

    made = Moving()
    plan = run(compose(made), label="moving", until=2 * h)
    assert plan.check() == ()
    result = plan.execute()
    assert "conflicting-balances" in [d.code for d in result.findings]
    assert isinstance(result.value(made.x), Inconsistent)


def test_pinned_value_constrains_even_an_independent_question() -> None:
    class Fixed(Component):
        x = variable(low=1)
        y = variable(low=0, high=1)
        fixed = balance(x, 0)

    made = Fixed()
    plan = run(compose(made), label="outside")
    assert isinstance(plan.solve(made.y), Inconsistent)
    assert isinstance(plan.solve(made.x), Inconsistent)


@pytest.mark.parametrize("opening", [None, 1])
def test_objective_alone_determines_derived_value(opening: int | None) -> None:
    class Choice(Component):
        x = variable(low=0, high=3, start=opening)
        aim = objective(most(x))
        double = derive(2 * x)

    made = Choice()
    plan = run(compose(made), label="choice", until=1 * h)
    assert plan.solve(2 * made.x) == Known(6 * each)
    assert plan.value(made.double) == Known(6 * each)
    assert plan.execute().value(made.double) == Known(6 * each)
    assert plan.value(made.double, given={made.x: 2 * each}) == Known(4 * each)
    assert isinstance(plan.solve(made.x, given={made.x: 4 * each}), Inconsistent)
    assert isinstance(plan.value(made.double, given={made.x: 4 * each}), Inconsistent)


def test_grants_use_the_same_objective_as_the_requested_rate() -> None:
    class Transfer(Component):
        pool: Stock = reads_amount(each)
        x = variable(each / h, low=0, high=3, start=1)
        aim = objective(most(x))
        send = flow(source=pool, target=external("out"), rate=x)

    box = Cell("box")
    pool = box.stock(box.subject("p", "object"), "amount", each)
    made = Transfer(pool=pool)
    plan = run(compose(box, made), label="transfer", start={pool: 12 * each})
    assert plan.rate(made.send) == Known(3 * each / h)
    assert plan.grants(pool) == Known({made.send.key: 3 * each / h})


class Bent(Component):
    source = "Invented."
    x = variable(low=0, high=2)
    y = variable(low=0, high=2)
    sum_ = balance(x + y, 3)
    aim = objective(most(x * y))


def test_an_aim_that_is_not_a_straight_line_is_unresolved() -> None:
    made = Bent()
    answer = run(compose(made), label="bent").solve(made.x)
    assert isinstance(answer, Unresolved)
    assert "bent.x × bent.y is not linear in the unknowns" in answer.tried


def test_a_value_nobody_supplied_is_not_called_a_bend() -> None:
    cell, sugar, _, _ = flask()
    made = Metabolism(sugar_outside=sugar)
    answer = run(compose(cell, made), label="no sugar stated").solve(made.growth)
    assert answer == Unresolved("metabolism.supply reads medium.sugar, which was not supplied.")


def test_the_exact_answers_match_another_solver() -> None:
    """HiGHS, given the same network as a matrix, finds the same best growth and the same ranges."""
    numpy = pytest.importorskip("numpy")
    optimize = pytest.importorskip("scipy.optimize")
    plan, m = still(Fastest)
    # unknowns: carrier a, carrier b, unused, oxygen, split, burn, ferment, upkeep, growth
    rows = numpy.array(
        [
            [1, 1, 1, 0, 0, 0, 0, 0, 0],
            [1, 1, 0, 0, -1, 0, 0, 0, 0],
            [0, 0, 0, 0, 2, -1, -1, 0, -4],
            [0, 0, 0, 1, 0, -3, 0, 0, 0],
            [0, 0, 0, 0, 2, 12, 0, -1, -40],
        ],
        float,
    )
    right = numpy.array([10, 0, 0, 0, 0], float)
    bounds = [(0, 8), (0, 8), (0, None), (0, 12), (0, None), (0, None), (0, None), (5, None), (0, None)]
    growth = [0, 0, 0, 0, 0, 0, 0, 0, 1]
    best = optimize.linprog([-c for c in growth], A_eq=rows, b_eq=right, bounds=bounds, method="highs")
    exact = plan.solve(m.growth)
    assert isinstance(exact, Known)
    assert -best.fun == pytest.approx(float(exact.value.value), rel=1e-9)
    held = numpy.vstack([rows, growth])
    level = numpy.append(right, -best.fun)
    for column, what in enumerate([m.carrier_a, m.carrier_b, m.unused, m.oxygen, m.split, m.burn, m.ferment]):
        cost = [float(i == column) for i in range(9)]
        low = optimize.linprog(cost, A_eq=held, b_eq=level, bounds=bounds, method="highs").fun
        high = -optimize.linprog([-c for c in cost], A_eq=held, b_eq=level, bounds=bounds, method="highs").fun
        ours = plan.solve(what)
        assert isinstance(ours, (Known, Bounded))
        ends = (ours.value, ours.value) if isinstance(ours, Known) else (ours.low, ours.high)
        assert [float(e.value) for e in ends] == pytest.approx([low, high], rel=1e-7, abs=1e-7)


def test_the_exact_simplex_matches_another_solver_on_random_problems() -> None:
    """Feasibility, each aim's best value in order, and the range of every unknown over the best states."""
    numpy = pytest.importorskip("numpy")
    optimize = pytest.importorskip("scipy.optimize")
    chance = random.Random(11)

    def highs(cost: list[int], a: list[list[int]], b: list[float], bounds: list[tuple[int | None, int | None]]) -> tuple[int, float | None]:
        given = {"A_eq": numpy.array(a, float), "b_eq": numpy.array(b, float)} if a else {}
        out = optimize.linprog(cost, bounds=bounds, method="highs", **given)
        return out.status, (out.fun if out.status == 0 else None)

    seen = {"infeasible": 0, "unlimited": 0, "range": 0, "one value": 0}
    for _ in range(160):
        n = chance.randint(2, 6)
        bounds: list[tuple[int | None, int | None]] = []
        for _ in range(n):
            kind = chance.random()
            low = None if kind < 0.15 else chance.randint(-3, 2)
            high = None if 0.1 < kind < 0.35 else (low or 0) + chance.randint(0, 6)
            bounds.append((low, high))
        a = [[chance.choice([0, 0, 1, -1, 2, -2, 3]) for _ in range(n)] for _ in range(chance.randint(0, n))]
        point = [chance.randint(-2, 4) for _ in range(n)]
        b = [float(sum(c * x for c, x in zip(row, point)) + (chance.random() < 0.1)) for row in a]
        free = [
            Free(f"x{i}", each, None if lo is None else q(lo, each), None if hi is None else q(hi, each))
            for i, (lo, hi) in enumerate(bounds)
        ]
        region = _Region([([Fraction(c) for c in row], Fraction(v)) for row, v in zip(a, b)], free)
        status, _ = highs([0] * n, a, b, bounds)
        assert region.feasible == (status == 0)
        if not region.feasible:
            seen["infeasible"] += 1
            continue
        stopped = False
        for _ in range(chance.randint(0, 2)):
            weights = [chance.choice([0, 1, -1, 2]) for _ in range(n)]
            wants_most = chance.random() < 0.5
            ours = region.extreme([Fraction(w) for w in weights], wants_most)
            status, theirs = highs([-w if wants_most else w for w in weights], a, b, bounds)
            if ours is None:
                assert status in (3, 4)
                seen["unlimited"] += 1
                stopped = True
                break
            assert theirs is not None
            assert float(ours) == pytest.approx(-theirs if wants_most else theirs, rel=1e-7, abs=1e-7)
            region.keep_best()
            a, b = [*a, weights], [*b, float(ours)]
        if stopped:
            continue
        for i in range(n):
            one = [int(j == i) for j in range(n)]
            for wants_most in (False, True):
                ours = region.extreme([Fraction(w) for w in one], wants_most)
                status, theirs = highs([-w if wants_most else w for w in one], a, b, bounds)
                if ours is None:
                    assert status in (3, 4)
                else:
                    assert theirs is not None
                    assert float(ours) == pytest.approx(-theirs if wants_most else theirs, rel=1e-6, abs=1e-6)
            ends = [region.extreme([Fraction(w) for w in one], end) for end in (False, True)]
            if None not in ends:
                seen["one value" if ends[0] == ends[1] else "range"] += 1
    assert all(count > 20 for count in seen.values()), seen


# ----- over time ---------------------------------------------------------------------------------


def culture(
    sugar_at_start: Fraction | int, until: Fraction, grams: Fraction = Fraction(1, 100)
) -> tuple[Run, Metabolism, Stock, Stock, Stock]:
    cell, sugar, acid, mass = flask()
    made = Metabolism(sugar_outside=sugar)
    grown = Culture(sugar=sugar, mass=mass, acid=acid, split=made.split, ferment=made.ferment, growth=made.growth)
    aimed = Thrifty(growth=made.growth, carrier_b=made.carrier_b)
    start = {sugar: sugar_at_start * mmol, acid: 0 * mmol, mass: grams * g}
    one = run(compose(cell, made, grown, aimed), label="culture", until=until * h, start=start)
    return one, made, sugar, acid, mass


def number(answer: object) -> float:
    assert isinstance(answer, (Known, Approximate)), answer
    assert isinstance(answer.value, Quantity)
    return float(answer.value.value)


def test_rates_chosen_by_the_objective_drive_a_culture() -> None:
    """The engine chooses the rates afresh at every evaluation. An independent solution agrees."""
    numpy = pytest.importorskip("numpy")
    optimize = pytest.importorskip("scipy.optimize")
    integrate = pytest.importorskip("scipy.integrate")
    one, m, sugar, acid, mass = culture(20, Fraction(1, 2))
    result = one.execute()
    assert result.status == "settled"
    assert result.findings == ()
    # At the start the rates are exact. Sugar is plentiful, air limits burning, and the rest is fermented.
    assert result.value(m.oxygen, at=0 * h) == Known(q(12))
    # 20 mmol outside supplies 220/21. Split in two and burned as far as the air allows, that leaves
    # 2 × 220/21 + 48 - 5 of energy for growth, at 40 a gram.
    assert result.value(m.growth, at=0 * h) == Known(q(Fraction(1343, 840), each / h))
    assert isinstance(result.value(mass), Approximate)

    rows = numpy.array(
        [
            [1, 1, 1, 0, 0, 0, 0, 0, 0],
            [1, 1, 0, 0, -1, 0, 0, 0, 0],
            [0, 0, 0, 0, 2, -1, -1, 0, -4],
            [0, 0, 0, 1, 0, -3, 0, 0, 0],
            [0, 0, 0, 0, 2, 12, 0, -1, -40],
        ],
        float,
    )
    bounds = [(0, 8), (0, 8), (0, None), (0, 12), (0, None), (0, None), (0, None), (5, None), (0, None)]

    def slope(_: float, y: list[float]) -> list[float]:
        right = numpy.array([11 * y[0] / (1 + y[0]), 0, 0, 0, 0])
        best = optimize.linprog([0, 0, 0, 0, 0, 0, 0, 0, -1], A_eq=rows, b_eq=right, bounds=bounds, method="highs")
        return [-best.x[4] * y[1], best.x[8] * y[1], best.x[6] * y[1]]

    theirs = integrate.solve_ivp(slope, (0, 0.5), [20, 0.01, 0], rtol=1e-11, atol=1e-13).y[:, -1]
    ours = [number(result.value(what)) for what in (sugar, mass, acid)]
    assert ours == pytest.approx(list(theirs), rel=1e-7)


def test_a_culture_that_cannot_meet_its_upkeep_stops_and_says_why() -> None:
    """With little sugar left, no rates satisfy the balances. The model does not say what a starved cell does.

    A gram of cells needs 5/26 mmol of sugar an hour for its upkeep. Below 5/281 mmol outside,
    the supply is less than that.
    """
    one, m, sugar, _, mass = culture(Fraction(1, 40), Fraction(1), grams=Fraction(1))
    result = one.execute()
    assert result.status == "open"
    stopped = next(f for f in result.findings if f.code == "integration-stopped")
    assert "No values of the unknowns satisfy metabolism.air, metabolism.energy" in stopped.because
    assert stopped.at is not None and 0 < stopped.at.value < Fraction(1, 10)
    assert isinstance(result.value(mass, at=0 * h), Known)
    late = result.value(m.growth)
    assert isinstance(late, Unknown) and "No values of the unknowns satisfy" in late.reason
    # A relation that reads a lost amount is reported as that, and not as one that bends.
    assert not any("not linear" in f.because for f in result.findings)


def test_a_culture_that_starts_starved_is_refused() -> None:
    one, _, _, _, _ = culture(Fraction(1, 100), Fraction(1))
    assert "conflicting-balances" in [d.code for d in one.check()]
    with pytest.raises(ExecutionRefused, match="conflicting-balances"):
        one.execute()


class Wear(Component):
    """One carrier wears out as it is used. Its rate reads a rate the objective may leave undecided."""

    source = "Invented."
    carrier_a: Variable = reads_variable(flux)
    growth: Variable = reads_variable(each / h)
    mass: Stock = reads_amount(g)
    worn: Stock = reads_amount(mmol)
    wear = flow(source=external("use"), target=worn, rate=carrier_a * mass)


def worn_culture(aim: type[Component]) -> tuple[Run, Metabolism, Stock, Stock]:
    cell, sugar, acid, mass = flask()
    worn = cell.stock(cell.subject("carriers", "carriers"), "worn", mmol)
    made = Metabolism(sugar_outside=sugar)
    grown = Culture(sugar=sugar, mass=mass, acid=acid, split=made.split, ferment=made.ferment, growth=made.growth)
    used = Wear(carrier_a=made.carrier_a, growth=made.growth, mass=mass, worn=worn)
    wanted = {"growth": made.growth, "carrier_b": made.carrier_b}
    aimed = aim(**{k: v for k, v in wanted.items() if k in aim.__annotations__})
    start = {sugar: 20 * mmol, acid: 0 * mmol, mass: Fraction(1, 100) * g, worn: 0 * mmol}
    one = run(compose(cell, made, grown, used, aimed), label="worn", until=Fraction(1, 10) * h, start=start)
    return one, made, mass, worn


def test_a_rate_that_reads_an_undecided_rate_is_an_open_question() -> None:
    """Nothing is chosen for the author. What does not depend on the choice is still computed."""
    one, m, mass, worn = worn_culture(Fastest)
    result = one.execute()
    assert result.status == "open"
    (finding,) = [f for f in result.findings if f.code == "undecided-rate"]
    assert finding.where == ("wear.wear", "metabolism.carrier_a")
    assert finding.needed == "One more relation, or a tie policy in the objective."
    assert isinstance(result.value(worn), Unknown)
    assert number(result.value(mass)) > 0.0116
    low_high = result.value(m.carrier_a, at=0 * h)
    # 220/21 comes in at the start and the other carrier brings at most 8 of it.
    assert low_high == Bounded(q(Fraction(52, 21)), q(8))


def test_the_tie_policy_settles_it() -> None:
    one, m, mass, worn = worn_culture(Thrifty)
    result = one.execute()
    assert result.status == "settled"
    assert result.value(m.carrier_a, at=0 * h) == Known(q(8))
    # The carrier runs at 8 throughout, and the mass only grows. That brackets what has worn.
    grown = number(result.value(mass))
    assert 8 * 0.01 * 0.1 < number(result.value(worn)) < 8 * grown * 0.1
