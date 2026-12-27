"""The kinds of answer a question can get (chapter 15).

A known zero, an unknown value, a bounded result, an inapplicable question, a
lost resolution, an inconsistency, an unresolved computation, a numerical
approximation and a set of alternative histories are different answers. Python's ``None``, ``0`` and exceptions would merge them, so each kind
has its own type. A function that returns an :data:`Answer` makes its caller
handle every kind. The type checker reports a kind that was forgotten.
"""

from __future__ import annotations

from dataclasses import dataclass

from cellmodel.description import Unknown

__all__ = [
    "Alternatives",
    "Answer",
    "Approximate",
    "Bounded",
    "Inapplicable",
    "Inconsistent",
    "Known",
    "LostResolution",
    "Unknown",
    "Unresolved",
]


@dataclass(frozen=True)
class Known[V]:
    """The value follows from what was supplied. A known zero is ``Known(0)``."""

    value: V

    def __str__(self) -> str:
        return str(self.value)


@dataclass(frozen=True)
class Bounded[V]:
    """Every arrangement that fits the supplied facts gives a value in this range."""

    low: V
    high: V

    def __str__(self) -> str:
        return f"at least {self.low} and at most {self.high}"


@dataclass(frozen=True)
class Inapplicable:
    """The question has no meaning for this subject in its present state."""

    reason: str

    def __str__(self) -> str:
        return f"inapplicable: {self.reason}"


@dataclass(frozen=True)
class LostResolution:
    """What was kept is coarser than the question."""

    kept: str
    needs: str

    def __str__(self) -> str:
        return f"lost resolution: only {self.kept} was kept"


@dataclass(frozen=True)
class Inconsistent:
    """Declarations that cannot all hold. No state satisfies them together."""

    declarations: tuple[str, ...]

    def __str__(self) -> str:
        return "inconsistent: " + " against ".join(self.declarations)


@dataclass(frozen=True)
class Unresolved:
    """A procedure found no answer and did not prove that none exists."""

    tried: str

    def __str__(self) -> str:
        return f"unresolved: {self.tried}"


@dataclass(frozen=True)
class Approximate[V]:
    """A numerical method approximated the declared law. The law itself was not changed.

    ``method`` says how, so a reader can tell a different number from a
    different law (chapter 19).
    """

    value: V
    method: str

    def __str__(self) -> str:
        return f"about {self.value}"


@dataclass(frozen=True)
class Alternatives[V]:
    """Several histories remain possible, and they give different answers.

    Each outcome is labelled by the choice that leads to it. No weights are
    attached: an order that nobody settled is not a probability.
    """

    outcomes: tuple[tuple[str, object], ...]
    because: str
    kept_on_purpose: bool = False

    def __str__(self) -> str:
        return "one of: " + "; ".join(f"{answer} if {label}" for label, answer in self.outcomes)


type Answer[V] = (
    Known[V]
    | Unknown
    | Bounded[V]
    | Inapplicable
    | LostResolution
    | Inconsistent
    | Unresolved
    | Approximate[V]
    | Alternatives[V]
)
"""Every kind of answer. ``Unknown`` is the value that was never supplied."""
