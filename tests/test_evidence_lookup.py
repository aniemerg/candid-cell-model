"""An applicable assertion and a report about one individual are different readings."""

from __future__ import annotations

import pytest

from cellmodel import (
    Cell,
    CompositionError,
    Evidence,
    EvidenceMatch,
    EvidenceStatus,
    Unknown,
    claim,
    compose,
    enables,
    occurs_in,
    on_copy,
    part_of,
    product,
    support,
)
from cellmodel.evidence import Qualification, Stated

form = product("P")
base = product("P", exact="P")
processed = product("P", exact="P-1")
relation = enables("sorting")
left, right = occurs_in("L"), occurs_in("R")
time = Qualification("time", "t")


def test_context_meets_restrictions_and_recorded_requires_them_on_one_row() -> None:
    generic = claim(subject=form, relation=relation, support=support("A", row=1))
    scoped = claim(subject=form, relation=relation, applies=(left, time), support=support("A", row=2))
    denial = claim(subject=form, relation=~relation, applies=left, support=support("B", row=3))
    ledger = Evidence("observations", (generic, scoped, denial))
    assert ledger.lookup(form, relation).status is EvidenceStatus.AFFIRMED
    match = ledger.lookup(form, relation, context=(left,))
    assert match.status is EvidenceStatus.BOTH
    assert [entry.claim for entry in match.affirmed] == [generic]
    assert [entry.claim for entry in match.denied] == [denial]
    explicit = ledger.lookup(form, relation, context=(left,), recorded=(left,))
    assert explicit.status is EvidenceStatus.DENIED
    assert ledger.lookup(form, relation, context=(right,)).status is EvidenceStatus.AFFIRMED
    assert ledger.lookup(form, relation, context=(right,), recorded=(right,)).status is EvidenceStatus.NEITHER
    # Requiring a qualification never silently adds it to the context.
    assert ledger.lookup(form, relation, context=(time,), recorded=(left,)).status is EvidenceStatus.NEITHER
    full = ledger.lookup(form, ~relation, context=iter((time, left)), recorded=iter((left, time)))
    assert full.status is EvidenceStatus.AFFIRMED
    assert full.relation == relation
    assert full.affirmed[0].claim is scoped
    assert full.context == full.recorded == {left, time}
    # The existing question asks for negatives in any context.
    assert ledger.denied(relation, among=(form,)) == (form,)


def test_two_rows_with_the_same_reference_cannot_supply_a_joint_qualification() -> None:
    ledger = Evidence("sheet", tuple(
        claim(subject=form, relation=relation, applies=q, support=support("A", reference="same"))
        for q in (left, time)
    ))
    match = ledger.lookup(form, relation, context=(left, time), recorded=(left, time))
    assert match.status is EvidenceStatus.NEITHER
    assert not match.affirmed and not match.denied


def test_identical_reports_from_different_ledgers_keep_their_sources() -> None:
    citation = support("A", row=3, reference="ref", supporting="item")
    row = claim(subject=base, relation=relation, support=citation)
    model = compose(Evidence("second", (row,), "file2"), Evidence("first", (row,), "file1"))
    found: EvidenceMatch = model.evidence_for(base, relation)
    assert [(r.ledger, r.source) for r in found.affirmed] == [("first", "file1"), ("second", "file2")]
    assert all(r.claim is row and r.claim.support is citation for r in found.affirmed)
    assert found.form == base and found.copy is None
    assert model.evidence_for(form, relation).status is EvidenceStatus.NEITHER
    assert model.evidence_for(processed, relation).status is EvidenceStatus.NEITHER
    assert model.evidence_for(base, part_of(relation.what)).status is EvidenceStatus.NEITHER


def test_two_copies_at_one_place_and_time_have_independent_reports() -> None:
    cell = Cell("inventory")
    h = cell.subject("h", "item", form=form)
    k = cell.subject("k", "item", form=form)
    unbound = cell.subject("u", "item")
    positive = claim(subject=form, relation=relation, applies=(on_copy(h.key), left, time),
                     support=support("report", row=1))
    negative = claim(subject=form, relation=~relation, applies=(on_copy(k.key), left, time),
                     support=support("report", row=2))
    model = compose(cell, Evidence("sheet", (positive, negative)))
    a = model.evidence_for(h, relation, context=(left, time))
    b = model.evidence_for("k", relation, context=(left, time))
    assert isinstance(a, EvidenceMatch) and isinstance(b, EvidenceMatch)
    assert (a.copy, a.status) == ("h", EvidenceStatus.AFFIRMED)
    assert (b.copy, b.status) == ("k", EvidenceStatus.DENIED)
    assert a.form == b.form == form
    assert a.affirmed[0].claim.subject.stated is Stated.UNSPECIFIED
    assert b.denied[0].claim is negative
    assert model.supported(relation, context=(on_copy("h"), left, time)) == ("h",)
    assert model.evidence_for(form, relation, context=(left, time)).status is EvidenceStatus.NEITHER
    elsewhere = model.evidence_for(h, relation, context=(right, time))
    assert isinstance(elsewhere, EvidenceMatch) and elsewhere.status is EvidenceStatus.NEITHER
    assert isinstance(model.evidence_for(unbound, relation), Unknown)
    with pytest.raises(KeyError):
        model.evidence_for("absent", relation)
    with pytest.raises(ValueError, match="one individual"):
        model.evidence_for(h, relation, context=(on_copy("k"),))


def test_a_form_level_claim_is_not_a_report_naming_a_copy() -> None:
    cell = Cell("inventory")
    h = cell.subject("h", "item", form=form)
    cell.subject("k", "item", form=form)
    row = claim(subject=form, relation=relation, applies=left, support=support("ledger"))
    model = compose(cell, Evidence("sheet", (row,)))
    assert model.supported(relation, context=iter((left,))) == ("h", "k")
    assert model.supported(relation, context=(left,)) == ("h", "k")
    general = model.evidence_for(h, relation, context=(left,))
    assert isinstance(general, EvidenceMatch) and general.status is EvidenceStatus.AFFIRMED
    specific = model.evidence_for(h, relation, context=(left,), recorded=(on_copy("h"),))
    assert isinstance(specific, EvidenceMatch) and specific.status is EvidenceStatus.NEITHER


def test_ambiguous_copy_identity_does_not_select_a_form_by_contribution_order() -> None:
    one, two = Cell("one"), Cell("two")
    one.subject("h", "item", form=form)
    two.subject("h", "item", form=base)
    with pytest.raises(CompositionError, match="h"):
        compose(one, two).evidence_for("h", relation)
    with pytest.raises(CompositionError, match="h"):
        compose(one, two).supported(relation, context=(on_copy("h"),))


def test_a_named_context_cannot_bypass_the_form_binding() -> None:
    inventory = Cell("inventory")
    inventory.subject("h", "item", form=base)
    inventory.subject("u", "item")
    ledger = Evidence("sheet", (claim(subject=form, relation=relation, support=support("A")),))
    model = compose(inventory, ledger)
    scope = (on_copy("h"),)
    assert ledger.lookup(form, relation, context=scope).copy is None
    assert model.evidence_for(base, relation, context=scope).copy == "h"
    for name in ("h", "u"):
        with pytest.raises(ValueError, match="not bound"):
            model.evidence_for(form, relation, context=(on_copy(name),))
    with pytest.raises(KeyError):
        model.evidence_for(form, relation, context=(on_copy("missing"),))
