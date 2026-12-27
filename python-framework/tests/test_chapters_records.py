"""Chapters 2, 4, 8, 11 and 15. Each number is computed from a supplied record."""

from fractions import Fraction

from cellmodel import (
    Answer,
    Bounded,
    Inapplicable,
    Inconsistent,
    Known,
    LostResolution,
    U,
    Unknown,
    Unresolved,
    each,
    nothing,
    overlap,
    product,
    unknown,
)
from cellmodel.evidence import Stated
from examples.ch02_forms import claims, copies
from examples.ch04_populations import periplakin, snapshots
from examples.ch08_products import nascent, pairings
from examples.ch11_space import crossings, histories
from examples.ch15_observations import answers, visitors

# ----- chapter 2 · claims ------------------------------------------------------


def test_only_the_form_with_affirmative_support_in_context_qualifies() -> None:
    assert copies.supported == ("q1",)
    assert copies.model.supported(claims.alpha_tubulin_binding) == ()


def test_a_claim_gives_no_count_and_a_supplied_inventory_gives_zero() -> None:
    assert isinstance(copies.asked_too_soon.opening("tubulin.contacts"), Inapplicable)
    assert copies.opening.opening(copies.contacts) == Known(0 * each)
    assert copies.opening.check() == ()


def test_merging_the_forms_invents_a_dispute() -> None:
    assert claims.cdk5r1.disputes() == ()
    assert len(claims.cdk5r1.merging_forms().disputes()) == 1
    assert claims.cdk5r1.denied(claims.alpha_tubulin_binding, among=[claims.Q, claims.F]) == (
        claims.F,
    )


def test_three_ways_to_name_a_form_stay_distinct() -> None:
    blank, base, processed = product("Q15078"), claims.Q, claims.F
    assert len({blank, base, processed}) == 3
    assert [f.stated for f in (blank, base, processed)] == [
        Stated.UNSPECIFIED,
        Stated.BASE,
        Stated.PROCESSED,
    ]


def test_claims_join_a_model_without_a_law() -> None:
    assert copies.model.claims() == tuple(sorted(claims.cdk5r1.claims, key=str))
    assert copies.model.events() == {} and copies.model.flows() == {}
    assert copies.model.check() == ()


# ----- chapter 4 · populations -------------------------------------------------


def test_every_smaller_count_agrees_and_the_joint_count_differs() -> None:
    one, two = snapshots.snapshot_I, snapshots.snapshot_II
    for single in ["D", "F", "C"]:
        assert one.number(single) == two.number(single) == Known(2)
    for pair in [("D", "F"), ("D", "C"), ("F", "C")]:
        assert one.number(*pair) == two.number(*pair) == Known(1)
    assert periplakin.with_all_three(one) == Known(1)
    assert periplakin.with_all_three(two) == Known(0)


def test_binding_moves_one_count_and_a_named_copy_must_be_named() -> None:
    try:
        periplakin.bind(snapshots.snapshot_II, D=True, F=True)
    except ValueError as error:
        assert "Say which one changes" in str(error)
    else:
        raise AssertionError("An anonymous move took the only named copy.")
    after = periplakin.bind(snapshots.snapshot_II, D=True, F=True, copy="a")
    assert periplakin.with_all_three(after) == Known(1)
    assert after.total() == 4 and after.named["a"] == {"D", "F", "C"}


def test_a_uniform_choice_weights_classes_by_their_copies() -> None:
    chances = snapshots.free_copies.chance_by_class()
    assert chances == {frozenset({"first"}): Fraction(3, 4), frozenset(): Fraction(1, 4)}


def test_an_unrecorded_overlap_is_a_range_that_the_next_rule_carries() -> None:
    both = overlap(10, 6, 7)
    assert both == Bounded(3, 6)
    assert periplakin.enough(both, 2) == Known(True)
    assert isinstance(periplakin.enough(both, 5), Unknown)
    assert periplakin.enough(both, 7) == Known(False)


# ----- chapter 8 · products ----------------------------------------------------


def test_the_pairing_decides_and_the_contact_counts_cannot() -> None:
    assert nascent.qualifying_polymerases(pairings.pairing_I) == Known(2)
    assert nascent.qualifying_polymerases(pairings.pairing_II) == Known(0)
    assert nascent.factors_with_two_contacts(pairings.pairing_I) == Known(2)
    assert nascent.factors_with_two_contacts(pairings.pairing_II) == Known(2)


def test_the_origin_outlives_the_job_and_the_current_relation_does_not() -> None:
    later = pairings.after_J1
    assert pairings.r1.origin is pairings.J1
    assert later.current_product("p1") is nothing
    assert later.current_product("p2") == pairings.r2
    assert nascent.qualifying_polymerases(later) == Known(1)


# ----- chapter 11 · space ------------------------------------------------------


def test_whole_routes_need_both_ends_of_one_crossing() -> None:
    assert crossings.whole_routes(histories.history_I) == Known(2)
    assert crossings.whole_routes(histories.history_II) == Known(3)
    assert crossings.whole_routes_from_totals(5, 3, 4) == Bounded(2, 3)


def test_both_histories_move_the_same_amount() -> None:
    for history in (histories.history_I, histories.history_II):
        assert crossings.moved(history, "glutamate", covered=["glutamate"]) == Known(
            5 * U
        )
        assert sum(1 for c in history if crossings.starts_extrasynaptic(c.source)) == 3
        assert sum(1 for c in history if crossings.ends_in_presynaptic_cytosol(c.target)) == 4


def test_an_uncovered_substance_is_unknown_and_never_zero() -> None:
    sodium = crossings.moved(histories.history_I, "sodium", covered=["glutamate"])
    assert isinstance(sodium, Unknown) and "Zero would be a stronger claim" in sodium.needs


# ----- chapter 15 · observations -----------------------------------------------


def test_the_three_histories_give_the_table() -> None:
    table = {"+a +b +c": (3, 3, 3), "+a +b +c -c": (3, 3, 2), "+a -a +a +b": (3, 2, 2)}
    for history, (entries, distinct_visitors, final) in table.items():
        record = visitors.reading(history)
        assert visitors.entry_count(record) == Known(entries)
        assert visitors.visitors(record) == Known(distinct_visitors)
        assert visitors.final_occupants(record) == Known(final)


def test_entries_alone_cannot_give_the_final_count() -> None:
    first = visitors.reading("+a +b +c", keep_departures=False)
    second = visitors.reading("+a +b +c -c", keep_departures=False)
    assert first.entries == second.entries
    answer = visitors.final_occupants(second)
    assert isinstance(answer, Unknown) and answer.needs == "A balance or an endpoint."


def test_an_endpoint_inventory_answers_without_the_history() -> None:
    record = visitors.Record(
        opening=unknown("not kept"), entries=(), departures=unknown("not kept"),
        complete=False, final=2,
    )
    assert visitors.final_occupants(record) == Known(2)


def test_every_kind_of_answer_has_its_own_advice() -> None:
    kinds: list[Answer[int]] = [
        Known(0),
        Known(3),
        Unknown("x"),
        Bounded(2, 3),
        Inapplicable("x"),
        LostResolution("a total", "a profile"),
        Inconsistent(("a", "b")),
        Unresolved("x"),
    ]
    assert len({answers.what_the_author_can_do(k) for k in kinds}) == 8
