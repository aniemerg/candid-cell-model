"""Chapters with laws: 6, 7, 9, 10, 13, 14, 18, 19 and the authoring reference.

Each test asks the package for a number the edition states. Nothing here
advances time. A rate, a grant or a balance is evaluated in a supplied state.
"""

from fractions import Fraction

import pytest

from cellmodel import (
    Bounded,
    Inconsistent,
    Known,
    Quantity,
    T,
    U,
    UnitError,
    Unknown,
    Unresolved,
    amol,
    each,
    parameter,
    plain,
    s,
)
from cellmodel.model import ExecutionUnavailable, Run, Supplied


def value(answer: object) -> Quantity:
    assert isinstance(answer, Known), answer
    assert isinstance(answer.value, Quantity)
    return answer.value


def codes(run: Run) -> list[str]:
    return [d.code for d in run.check()]


# ----- chapter 6 -----------------------------------------------------------------


def test_two_histories_end_at_twelve_and_only_one_owes_the_donor() -> None:
    from examples.ch06_changes.chain import (
        current_length,
        donor_use_due_to_extension,
        primer_length,
    )
    from examples.ch06_changes.histories import eleven_then_one, twelve_then_none

    assert current_length(eleven_then_one) == current_length(twelve_then_none) == 12
    assert donor_use_due_to_extension(eleven_then_one) == 1
    assert donor_use_due_to_extension(twelve_then_none) == 0
    assert (primer_length(eleven_then_one), primer_length(twelve_then_none)) == (11, 12)
    assert (eleven_then_one.udp_glucose, eleven_then_one.udp) == (1, 1)


def test_an_extension_is_refused_when_a_need_is_not_met() -> None:
    from dataclasses import replace

    from examples.ch06_changes.chain import NotPermitted, extend
    from examples.ch06_changes.histories import primer

    for unmet in (
        replace(primer(11), competent_assembly=False),
        replace(primer(11), suitable_end=False),
        replace(primer(11), udp_glucose=0),
    ):
        with pytest.raises(NotPermitted):
            extend(unmet)


# ----- chapter 7 -----------------------------------------------------------------


def test_the_control_changes_only_the_flow_it_is_wired_to() -> None:
    from examples.ch07_functions.run import (
        R,
        no_control,
        on_production,
        on_removal,
        scale_production,
        scale_removal,
        turnover,
    )

    at_five: Supplied = {R: 5 * amol}
    assert value(no_control.rate(turnover.make)) == 2 * amol / s
    assert value(no_control.rate(turnover.remove)) == 1 * amol / s
    assert value(no_control.rate(turnover.remove, at_five)) == 1.25 * amol / s

    production_on: Supplied = {R: 5 * amol, on_production.switch: True}
    assert value(scale_production.rate(turnover.make, production_on)) == 0.5 * amol / s
    assert value(scale_production.rate(turnover.remove, production_on)) == 1.25 * amol / s

    removal_on: Supplied = {R: 5 * amol, on_removal.switch: True}
    assert value(scale_removal.rate(turnover.make, removal_on)) == 2 * amol / s
    assert value(scale_removal.rate(turnover.remove, removal_on)) == 0.3125 * amol / s
    for run in (no_control, scale_production, scale_removal):
        assert run.check() == ()


def test_the_switch_starts_off_so_the_opening_rate_is_the_baseline() -> None:
    from examples.ch07_functions.run import scale_production, turnover

    assert value(scale_production.rate(turnover.make)) == 2 * amol / s


def test_the_response_function_runs_on_real_values_and_checks_its_domain() -> None:
    from examples.ch07_functions.rna import adjust

    assert adjust(2 * amol / s, True, 0.25 * each) == 0.5 * amol / s
    assert adjust(2 * amol / s, False, 0.25 * each) == 2 * amol / s
    with pytest.raises(ValueError, match="negative"):
        adjust(-2 * amol / s, True, 0.25 * each)


def test_a_factor_outside_its_valid_range_is_refused() -> None:
    from examples.ch07_functions.run import on_production, scale_production

    with pytest.raises(ValueError, match="valid range"):
        parameter(1.5, within=(0, 1))
    too_large = scale_production.with_parameters({on_production.scale: 2 * each}, label="2")
    assert codes(too_large) == ["wrong-value"]


def test_two_controls_on_one_rate_are_an_open_question() -> None:
    from examples.ch07_functions.run import turnover, two_controls

    assert codes(two_controls) == ["unsettled-control"]
    assert isinstance(two_controls.rate(turnover.make), Unresolved)


def test_the_order_of_two_adjustments_changes_the_result() -> None:
    from examples.ch07_functions.order import limit_then_scale, scale_then_limit

    assert scale_then_limit(2 * amol / s, 3, 4 * amol / s) == 4 * amol / s
    assert limit_then_scale(2 * amol / s, 3, 4 * amol / s) == 6 * amol / s


# ----- chapter 9 -----------------------------------------------------------------


def test_a_second_receptor_does_not_double_the_chance() -> None:
    from examples.ch09_histories.capture import captured_by, won_by

    one, two = ("r1",), ("r1", "r2")
    assert captured_by(1, one) == Fraction(1, 4)
    assert captured_by(1, two) == Fraction(3, 8)
    assert captured_by(3, one) == Fraction(1, 2)
    assert captured_by(3, two) == Fraction(3, 4)
    assert won_by("r1", two) == won_by("r2", two) == Fraction(3, 8)


def test_the_receptors_of_one_vesicle_share_its_delivery_time() -> None:
    from examples.ch09_histories.capture import histories

    total = sum((p for _, p in histories(("r1", "r2")).outcomes), Fraction(0))
    assert total == 1
    assert {h.delivered_at for h, _ in histories(("r1", "r2")).outcomes} == {
        Fraction(1, 2),
        Fraction(2),
    }


def test_select_the_participant_before_its_outcome() -> None:
    from examples.ch09_histories.selection import candidate_then_outcome, descriptions_uniformly

    assert [p for _, p in candidate_then_outcome.outcomes] == [
        Fraction(1, 4),
        Fraction(1, 4),
        Fraction(1, 2),
    ]
    assert descriptions_uniformly.probability(lambda o: o.startswith("first")) == Fraction(2, 3)


def test_the_rate_equations_conserve_probability() -> None:
    from examples.ch09_histories.rates import one_receptor, two_receptors, x, y, z

    assert one_receptor.check() == ()
    assert [value(one_receptor.rate_of_change(v)) for v in (x, y, z)] == [-1 / T, 1 / T, 0 / T]
    half: Supplied = {x: 0.5 * each, y: 0.5 * each, z: 0 * each}
    rates = [value(two_receptors.rate_of_change(v, half)) for v in (x, y, z)]
    assert rates == [-0.5 / T, -0.5 / T, 1 / T]
    assert sum(rates, 0 / T) == 0 / T


# ----- chapter 10 ----------------------------------------------------------------


def grants(run: Run, given: Supplied | None = None) -> tuple[Quantity, Quantity]:
    from examples.ch10_sharing.run import other, supply, synthesis

    found = run.grants(supply, given)
    assert isinstance(found, Known)
    return found.value[synthesis.use.key], found.value[other.use.key]


def test_two_claimants_without_a_policy_leave_the_split_open() -> None:
    from examples.ch10_sharing.run import no_policy, supply

    assert codes(no_policy) == ["unshared-stock"]
    assert isinstance(no_policy.grants(supply), Unknown)


def test_the_policy_decides_the_grants_and_the_starting_stock_does_not() -> None:
    from examples.ch10_sharing.run import (
        four_priority,
        four_proportional,
        supply,
        two_proportional,
    )

    third = Fraction(1, 3)
    assert grants(four_proportional) == (4 * third * U / T, 2 * third * U / T)
    assert grants(two_proportional) == grants(four_proportional)
    assert grants(four_priority) == (2 * U / T, 0 * U / T)
    assert grants(four_proportional, {supply: 0 * U}) == (0 * U / T, 0 * U / T)
    for run in (four_proportional, two_proportional, four_priority):
        assert run.check() == ()


# ----- chapter 13 ----------------------------------------------------------------


def test_net_outward_charge_is_derived_as_x_minus_y() -> None:
    from examples.ch13_physics.run import net_outward_charge, pump, sodium_return

    assert net_outward_charge == {pump.pump.key: 1, sodium_return.back.key: -1}


def test_the_pump_rate_follows_the_fuel_in_the_supplied_state() -> None:
    from examples.ch13_physics.run import atp, no_capacity, pump, sodium_return, two_seconds

    assert two_seconds.check() == ()
    assert value(two_seconds.rate(pump.pump)) == 4 * amol / s
    assert value(two_seconds.rate(pump.pump, {atp: 4 * amol})) == 3 * amol / s
    assert value(two_seconds.rate(sodium_return.back)) == 2 * amol / s
    assert value(no_capacity.rate(pump.pump)) == 0 * amol / s


def test_one_extent_changes_transport_and_chemistry_together() -> None:
    from examples.ch13_physics.run import atp, k_in, model, na_in, na_out, proton, pump, water

    changed = model.effects(pump.pump, 4 * amol)
    assert changed[na_in.key] == -12 * amol
    assert changed[na_out.key] == 12 * amol
    assert changed[k_in.key] == 8 * amol
    assert changed[atp.key] == changed[water.key] == -4 * amol
    assert changed[proton.key] == 4 * amol


# ----- chapter 14 ----------------------------------------------------------------


def test_the_force_balance_gives_the_speed() -> None:
    from examples.ch14_motion.run import heavy_load, light_load, transport
    from examples.ch14_motion.transport import L

    assert light_load.check() == ()
    assert value(light_load.solve(transport.velocity)) == 2 * L / T
    assert value(heavy_load.solve(transport.velocity)) == 1 * L / T
    assert value(light_load.rate_of_change(transport.position)) == 2 * L / T


def test_the_balance_does_not_apply_once_motion_has_ended() -> None:
    from examples.ch14_motion.run import light_load, transport

    assert isinstance(light_load.solve(transport.velocity, {transport.moving: False}), Unknown)


def test_a_balance_must_equate_like_units() -> None:
    from cellmodel import balance, variable
    from examples.ch14_motion.transport import L, force

    with pytest.raises(UnitError):
        balance(variable(L / T), 2 * force)


# ----- chapter 18 ----------------------------------------------------------------


def test_both_descriptions_give_the_same_opening_rates() -> None:
    from examples.ch18_time.run import (
        P,
        R,
        back,
        edited,
        pump,
        rate_one,
        rate_two,
        unphosphorylated,
    )

    for run in (unphosphorylated, edited, rate_one, rate_two):
        assert run.check() == ()
    assert value(unphosphorylated.rate(pump.pump)) == value(rate_one.rate_of_change(P))
    assert value(edited.rate(pump.pump)) == value(rate_two.rate_of_change(P)) == 2 * U / T
    assert value(unphosphorylated.rate(back.back)) == value(rate_one.rate_of_change(R))
    assert value(edited.rate(back.back)) == value(rate_two.rate_of_change(R)) == 1 * U / T


def test_the_pump_requests_nothing_from_an_empty_source() -> None:
    from examples.ch18_time.run import C, edited, pump
    from examples.ch18_time.transfers import pump_request

    assert value(edited.rate(pump.pump, {C: 0 * U})) == 0 * U / T
    assert pump_request(8 * U, True, 1 * U / T, 2 * U / T) == 2 * U / T
    assert pump_request(8 * U, False, 1 * U / T, 2 * U / T) == 1 * U / T
    assert pump_request(0 * U, True, 1 * U / T, 2 * U / T) == 0 * U / T


def test_the_holdings_are_recovered_from_the_transfers() -> None:
    from examples.ch18_time.run import C_, P, R, S_, rate_one, rate_two

    assert value(rate_one.solve(C_)) == 8 * U
    assert value(rate_one.solve(S_)) == 2 * U
    last_row: Supplied = {P: 6 * U, R: 4.446 * U}
    assert plain(value(rate_two.solve(S_, last_row))) == "3.554 U"
    assert plain(value(rate_two.solve(C_, last_row))) == "6.446 U"


def test_a_wrong_answer_that_conserves_calcium_is_caught() -> None:
    from examples.ch18_time.run import C_, P, R, S_, rate_two

    submitted: Supplied = {P: 6 * U, R: 4.446 * U, C_: 5.554 * U, S_: 4.446 * U}
    residuals = rate_two.residuals(submitted)
    assert sorted(plain(r) for r in residuals.values()) == ["-0.892 U", "0.892 U"]
    corrected: Supplied = {P: 6 * U, R: 4.446 * U, C_: 6.446 * U, S_: 3.554 * U}
    assert all(r == 0 * U for r in rate_two.residuals(corrected).values())


# ----- chapter 19 ----------------------------------------------------------------


def test_the_pump_as_relations_recovers_each_amount_from_the_extents() -> None:
    from examples.ch19_foundations.pump import pump, two_seconds

    assert two_seconds.check() == ()
    assert value(two_seconds.rate_of_change(pump.X)) == 4 * amol / s
    later: Supplied = {pump.X: 4 * amol, pump.Y: 2 * amol}
    assert value(two_seconds.solve(pump.A, later)) == 4 * amol
    assert value(two_seconds.solve(pump.N, later)) == 20 * amol
    assert value(two_seconds.solve(pump.K, later)) == 68 * amol
    assert value(two_seconds.rate_of_change(pump.X, later)) == 3 * amol / s
    assert value(two_seconds.value(pump.outside_sodium)) == 70 * amol


def test_the_stated_answer_at_two_seconds_satisfies_the_balances() -> None:
    from examples.ch19_foundations.pump import pump, two_seconds

    stated: Supplied = {pump.X: (8 - 1.85222) * amol, pump.Y: 4 * amol}
    assert plain(value(two_seconds.solve(pump.N, stated)), 3) == "15.557 amol"


def test_a_start_that_contradicts_a_balance_is_reported() -> None:
    from examples.ch19_foundations.pump import pump, two_seconds

    wrong = two_seconds.changing({pump.N: 31 * amol}, label="sodium starts at 31")
    assert codes(wrong) == ["inconsistent-start"]


def test_conflict_several_answers_and_no_answer_are_told_apart() -> None:
    from examples.ch19_foundations.several import (
        a,
        b,
        both_one,
        two_authors,
        with_equal,
        with_product,
    )

    assert two_authors.check() == ()
    assert value(two_authors.solve(a + b)) == 1 * each
    assert two_authors.solve(a) == Bounded(0 * each, 1 * each)
    assert value(with_equal.solve(a)) == value(with_equal.solve(b)) == 0.5 * each
    assert isinstance(both_one.solve(a), Inconsistent)
    assert codes(both_one) == ["conflicting-balances"]
    assert isinstance(with_product.solve(a), Unresolved)


def test_a_conflict_names_a_smallest_set_of_relations() -> None:
    from examples.ch19_foundations.several import a, both_one

    found = both_one.solve(a)
    assert isinstance(found, Inconsistent)
    assert len(found.declarations) == 3


# ----- chapter 20 ----------------------------------------------------------------


def test_a_second_reader_reverses_the_sign_and_moves_nothing() -> None:
    from examples.ch20_authoring.passage import (
        Calcium,
        J,
        after,
        inward_charge,
        outward_charge,
    )

    before = Calcium(outside=5, cytosol=0)
    assert after(J, before) == Calcium(outside=4, cytosol=1)
    assert (inward_charge(J), outward_charge(J)) == (2, -2)
    assert before == Calcium(outside=5, cytosol=0)
    with pytest.raises(ValueError):
        after(J, Calcium(outside=0, cytosol=0))


# ----- every chapter -------------------------------------------------------------


def test_no_run_in_these_chapters_can_be_executed() -> None:
    from examples.ch07_functions.run import no_control
    from examples.ch13_physics.run import two_seconds
    from examples.ch19_foundations.several import two_authors

    for run in (no_control, two_seconds, two_authors):
        with pytest.raises(ExecutionUnavailable):
            run.execute()
