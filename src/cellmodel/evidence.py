"""Claims: grounds for an author's choice (chapter 2).

A claim has no clock. It records which exact form an assertion was attached
to, what relation was asserted, which qualifications belong to it and why it is
supported. A rule is a separate declaration. Declaring a claim never creates a
contact, an activity or a change in the simulated cell.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from enum import Enum

from cellmodel.description import Contribution

__all__ = [
    "Claim",
    "Evidence",
    "EvidenceMatch",
    "EvidenceRow",
    "EvidenceStatus",
    "Product",
    "Qualification",
    "Relation",
    "Stated",
    "Support",
    "claim",
    "enables",
    "occurs_in",
    "on_copy",
    "part_of",
    "product",
    "support",
]


class Stated(Enum):
    """How the identifier on an assertion names a form."""

    UNSPECIFIED = "the form was left blank"
    BASE = "the base accession, explicitly used as the form"
    PROCESSED = "a processed product"


@dataclass(frozen=True)
class Product:
    """The exact identifier attached to one assertion."""

    accession: str
    exact: str = ""

    @property
    def stated(self) -> Stated:
        if not self.exact:
            return Stated.UNSPECIFIED
        return Stated.BASE if self.exact == self.accession else Stated.PROCESSED

    def __str__(self) -> str:
        return self.exact or f"{self.accession} (form unspecified)"


def product(accession: str, *, exact: str = "") -> Product:
    """The form an assertion names. Leave ``exact`` out only when the source left it blank."""
    return Product(accession, exact)


@dataclass(frozen=True)
class Relation:
    """What is asserted of the subject. ``negated`` is an explicit negative."""

    kind: str
    what: str
    negated: bool = False

    def __invert__(self) -> Relation:
        return replace(self, negated=not self.negated)

    def __str__(self) -> str:
        return f"{'NOT ' if self.negated else ''}{self.kind} {self.what}"


def enables(what: str) -> Relation:
    """The subject has this capacity. A capacity is not an occurrence."""
    return Relation("enables", what)


def part_of(what: str) -> Relation:
    """The subject is a member of this assembly."""
    return Relation("part of", what)


@dataclass(frozen=True)
class Qualification:
    """A restriction recorded with one claim. Qualifications of a claim belong together."""

    kind: str
    value: str

    def __str__(self) -> str:
        return f"{self.kind}({self.value})"


def occurs_in(where: str) -> Qualification:
    return Qualification("occurs_in", where)


def on_copy(key: str) -> Qualification:
    """Name one individual in a claim without changing the product form."""
    if not isinstance(key, str) or not key.strip():
        raise ValueError("Supply a copy name.")
    return Qualification("molecule", key)


def _individual(context: Iterable[Qualification]) -> str | None:
    keys = {q.value for q in context if q.kind == "molecule"}
    if len(keys) > 1:
        raise ValueError("A lookup can refer to only one individual.")
    return next(iter(keys), None)


@dataclass(frozen=True)
class Support:
    """Why the assertion is supported. Each field is kept separately."""

    code: str
    row: int | None = None
    reference: str = ""
    supporting: str = ""
    """A supporting identifier. It can point to an inference source and need not be a partner."""

    def __str__(self) -> str:
        return f"{self.code}, row {self.row}" if self.row is not None else self.code


def support(code: str, *, row: int | None = None, reference: str = "", supporting: str = "") -> Support:
    return Support(code, row, reference, supporting)


@dataclass(frozen=True)
class Claim:
    """One assertion from a record, in its recorded scope."""

    subject: Product
    relation: Relation
    support: Support
    applies: tuple[Qualification, ...] = ()

    def applies_in(self, context: Iterable[Qualification]) -> bool:
        """Whether a supplied context meets every qualification recorded with this claim."""
        return set(self.applies) <= set(context)

    def __str__(self) -> str:
        scope = f" where {', '.join(map(str, self.applies))}" if self.applies else ""
        return f"{self.subject}: {self.relation}{scope} [{self.support}]"


def claim(
    *,
    subject: Product,
    relation: Relation,
    support: Support,
    applies: Qualification | Iterable[Qualification] = (),
) -> Claim:
    """Record one assertion. It grounds a choice. It changes nothing in the cell."""
    scope = (applies,) if isinstance(applies, Qualification) else tuple(applies)
    return Claim(subject, relation, support, scope)


class EvidenceStatus(Enum):
    """Which signs occur among the matching rows. Neither sign settles an event."""

    AFFIRMED = "affirmed"
    DENIED = "denied"
    BOTH = "both"
    NEITHER = "neither"


@dataclass(frozen=True)
class EvidenceRow:
    """An original assertion and the contribution it came from."""

    ledger: str
    source: str
    claim: Claim


@dataclass(frozen=True)
class EvidenceMatch:
    """Both signs for one exact form and relation, with every matching source."""

    form: Product
    copy: str | None
    """The individual resolved through a model binding, if one was used."""
    relation: Relation
    context: frozenset[Qualification]
    recorded: frozenset[Qualification]
    affirmed: tuple[EvidenceRow, ...]
    denied: tuple[EvidenceRow, ...]

    @property
    def status(self) -> EvidenceStatus:
        if self.affirmed:
            return EvidenceStatus.BOTH if self.denied else EvidenceStatus.AFFIRMED
        return EvidenceStatus.DENIED if self.denied else EvidenceStatus.NEITHER


def _lookup(
    contributions: Iterable[Contribution],
    form: Product,
    relation: Relation,
    context: Iterable[Qualification],
    recorded: Iterable[Qualification],
    *,
    copy: str | None = None,
) -> EvidenceMatch:
    required = frozenset(recorded)
    supplied = frozenset(context)
    if copy is not None:
        supplied = supplied | {on_copy(copy)}
    _individual(supplied)
    positive = replace(relation, negated=False)
    negative = ~positive
    yes: list[EvidenceRow] = []
    no: list[EvidenceRow] = []
    for ledger in contributions:
        for row in ledger.claims:
            if row.subject != form or row.relation not in (positive, negative):
                continue
            # The required qualifications must occur together on this row.
            # Every restriction on the row must be met by the supplied context.
            if required <= frozenset(row.applies) <= supplied:
                matches = no if row.relation.negated else yes
                matches.append(EvidenceRow(ledger.name, ledger.source, row))
    return EvidenceMatch(form, copy, positive, supplied, required, tuple(yes), tuple(no))


@dataclass(frozen=True)
class Evidence:
    """A ledger of claims. It can join a model as a contribution without a law."""

    name: str
    claims: tuple[Claim, ...]
    source: str = ""
    merged: bool = field(default=False, repr=False)

    def about(self, subject: Product) -> tuple[Claim, ...]:
        """Claims attached to exactly this form."""
        return tuple(c for c in self.claims if c.subject == subject)

    def lookup(
        self,
        form: Product,
        relation: Relation,
        *,
        context: Iterable[Qualification] = (),
        recorded: Iterable[Qualification] = (),
    ) -> EvidenceMatch:
        """Return both signs for this form, applying the same restrictions to each.

        Context supplies facts that may satisfy a claim's restrictions.
        The qualifications in recorded must appear together on a claim.
        Requiring one never adds it to the supplied context. The signs refer
        to the positive form of relation.
        """
        return _lookup((self.describe(),), form, relation, context, recorded)

    def affirmed(
        self,
        relation: Relation,
        *,
        among: Iterable[Product],
        context: Iterable[Qualification] = (),
    ) -> tuple[Product, ...]:
        """Which of these forms have affirmative support for the relation in this context."""
        context = tuple(context)
        wanted = replace(relation, negated=False)
        return tuple(
            form
            for form in among
            if any(c.relation == wanted and c.applies_in(context) for c in self.about(form))
        )

    def denied(self, relation: Relation, *, among: Iterable[Product]) -> tuple[Product, ...]:
        """Which of these forms carry an explicit negative for the relation."""
        wanted = replace(relation, negated=True)
        return tuple(
            form for form in among if any(c.relation == wanted for c in self.about(form))
        )

    def disputes(self) -> tuple[tuple[Claim, Claim], ...]:
        """Affirmative and negative claims about the same form and relation.

        Both are kept. A run may accept either account or withhold the rule.
        """
        found: list[tuple[Claim, Claim]] = []
        for yes in self.claims:
            for no in self.claims:
                if (
                    not yes.relation.negated
                    and no.relation == ~yes.relation
                    and yes.subject == no.subject
                ):
                    found.append((yes, no))
        return tuple(found)

    def merging_forms(self) -> Evidence:
        """What the ledger would say if every form of an accession were treated as one.

        This is the mistake the chapter warns against. It is here so that a reader
        can see what it invents.
        """
        merged = tuple(replace(c, subject=Product(c.subject.accession, "")) for c in self.claims)
        return Evidence(self.name, merged, self.source, merged=True)

    def describe(self) -> Contribution:
        return Contribution(name=self.name, source=self.source, claims=self.claims)
