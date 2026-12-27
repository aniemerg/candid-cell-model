"""Describe a population by what can still happen to it."""

from cellmodel import Answer, Bounded, Known, Population, unknown

BY = ("D", "F", "C")  # at this desmosome, colocalized with the filament, bound to a cadherin


def with_all_three(copies: Population) -> Known[int]:
    """Number with D and F and C."""
    return copies.number("D", "F", "C")


def bind(copies: Population, *, D: bool, F: bool, copy: str | None = None) -> Population:
    """Binding on a copy moves one count from its (D, F, false) class to its (D, F, true) class."""
    held = {name for name, met in (("D", D), ("F", F)) if met}
    return copies.move_one(frm=held, to=held | {"C"}, copy=copy)


def enough(candidates: Bounded[int], needed: int) -> Answer[bool]:
    """Whether an activity that needs ``needed`` distinct qualifying copies has them."""
    if candidates.low >= needed:
        return Known(True)
    if candidates.high < needed:
        return Known(False)
    return unknown("It depends on the overlap, which was never recorded.", needs="The joint count.")
