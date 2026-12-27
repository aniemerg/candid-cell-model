"""Return the most informative answer available. Each kind is its own type."""

from typing import assert_never

from cellmodel import (
    Answer,
    Bounded,
    Inapplicable,
    Inconsistent,
    Known,
    LostResolution,
    Unknown,
    Unresolved,
)


def what_the_author_can_do(answer: Answer[int]) -> str:
    match answer:
        case Known(value=0):
            return "Use zero while that inventory is valid."
        case Known():
            return "Use the value."
        case Unknown():
            return "Supply a balance or endpoint."
        case Bounded():
            return "Propagate the bounds through the next rule."
        case Inapplicable():
            return "Change the question or give a new definition."
        case LostResolution():
            return "Request a profile in a new run."
        case Inconsistent():
            return "Identify the conflicting declarations."
        case Unresolved():
            return "Retain the unresolved status and any independent checks."
        case _:
            assert_never(answer)
