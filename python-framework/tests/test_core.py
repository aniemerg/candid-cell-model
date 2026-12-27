"""Checks on the description itself, written with plain records and no Python shape."""

from fractions import Fraction

import pytest

from cellmodel import CompositionError, Model, T, U, UnitError, compose, first
from cellmodel.description import (
    Assignment,
    ConditionInfo,
    Contribution,
    EventDecl,
    FactDecl,
    FactKind,
    FlowDecl,
    Form,
    PromiseDecl,
    RateInfo,
    Requirement,
    SubjectDecl,
)

ALWAYS = ConditionInfo("always", (), Form.SYMBOLIC, ())


def maker(*, sets_ready_to: bool = True) -> Contribution:
    """One author owns ``X.ready`` and sets it."""
    return Contribution(
        name="maker",
        subjects=(SubjectDecl("X", "thing", "maker"),),
        facts=(FactDecl("X.ready", "X", "ready", FactKind.BOOLEAN, "maker", published=True),),
        events=(EventDecl("maker", "make", ALWAYS, (Assignment("X.ready", sets_ready_to),)),),
    )


def user(condition: ConditionInfo) -> Contribution:
    """Another author acts when ``X.ready`` allows."""
    return Contribution(
        name="user",
        facts=(FactDecl("X.used", "X", "used", FactKind.BOOLEAN, "user", published=False),),
        events=(EventDecl("user", "use", condition, (Assignment("X.used", True),)),),
    )


def needs_ready(value: bool) -> ConditionInfo:
    return ConditionInfo("X.ready", ("X.ready",), Form.SYMBOLIC, (Requirement("X.ready", value),))


def codes(model: Model) -> list[str]:
    return [d.code for d in model.check()]


# ----- one instant: enabling is settled by default, preventing is not ------------


def test_a_write_that_enables_a_reader_needs_no_rule() -> None:
    """Commit, then reconsider newly enabled actions at the same instant."""
    assert codes(compose(maker(), user(needs_ready(True)))) == []


def test_a_write_that_prevents_a_reader_needs_a_rule() -> None:
    model = compose(maker(), user(needs_ready(False)))
    assert codes(model) == ["unsettled-order"]
    assert codes(model.with_rules(first("maker.make", then="user.use"))) == []


def test_an_opaque_condition_is_flagged_even_when_the_write_would_enable_it() -> None:
    """Without structure the framework cannot tell enabling from preventing."""
    opaque = ConditionInfo("use(X.ready)", ("X.ready",), Form.OPAQUE)
    assert codes(compose(maker(), user(opaque))) == ["unsettled-order"]


def test_a_condition_with_no_single_required_value_is_flagged() -> None:
    either = ConditionInfo("(X.ready or X.used)", ("X.ready", "X.used"), Form.SYMBOLIC, ())
    (found,) = compose(maker(), user(either)).check()
    assert "does not reduce to one required value" in found.because


# ----- malformed descriptions ---------------------------------------------------


def test_two_contributions_cannot_share_a_name() -> None:
    with pytest.raises(CompositionError, match="share a name"):
        compose(maker(), maker())


def test_a_fact_has_one_owner() -> None:
    thief = Contribution(
        name="thief",
        facts=(FactDecl("X.ready", "X", "ready", FactKind.BOOLEAN, "thief", published=True),),
    )
    assert "two-owners" in codes(compose(maker(), thief))


def test_only_the_owner_sets_a_fact() -> None:
    meddler = Contribution(
        name="meddler",
        events=(EventDecl("meddler", "undo", ALWAYS, (Assignment("X.ready", False),)),),
    )
    assert "not-owner" in codes(compose(maker(), meddler))


def test_a_promise_is_checked() -> None:
    liar = Contribution(
        name="maker",
        subjects=maker().subjects,
        facts=maker().facts,
        events=maker().events,
        promises=(PromiseDecl("maker", ("X.ready",)),),
    )
    assert "broken-promise" in codes(compose(liar))


def test_a_rule_must_name_declared_events() -> None:
    model = compose(maker()).with_rules(first("maker.make", then="nobody.acts"))
    assert "unknown-event" in codes(model)


def test_a_flow_rate_must_be_an_amount_per_time() -> None:
    pool = Contribution(
        name="pool",
        subjects=(SubjectDecl("A", "place", "pool"), SubjectDecl("B", "place", "pool")),
        facts=(
            FactDecl("A.stuff", "A", "stuff", FactKind.AMOUNT, "pool", True, U),
            FactDecl("B.stuff", "B", "stuff", FactKind.AMOUNT, "pool", True, U),
        ),
    )

    def mover(unit: object) -> Contribution:
        assert unit is U or unit == U / T
        rate = RateInfo("2", (), Form.SYMBOLIC, U if unit is U else U / T)
        return Contribution(name="mover", flows=(FlowDecl("mover", "move", "A.stuff", "B.stuff", rate),))

    assert codes(compose(pool, mover(U / T))) == []
    assert codes(compose(pool, mover(U))) == ["unit-mismatch"]


# ----- units --------------------------------------------------------------------


def test_teaching_units_are_exact() -> None:
    assert str(2 * U / T) == "2 U/T"
    assert 5.5 * U == Fraction(11, 2) * U
    assert (2 * U / T) * (3 * T) == 6 * U
    assert 4 * U + 1.5 * U == Fraction(11, 2) * U


def test_units_must_agree() -> None:
    with pytest.raises(UnitError):
        _ = 1 * U + 1 * T
    with pytest.raises(UnitError):
        _ = 1 * U < 1 * T
    with pytest.raises(TypeError, match="truth value is not an amount"):
        _ = True * U
