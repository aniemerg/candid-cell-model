"""Helpers shared by the tests: read an answer as the edition prints it."""

from __future__ import annotations

from fractions import Fraction

from cellmodel import Answer, Approximate, Known, Quantity
from cellmodel.result import Reading


def exact(answer: Answer[Reading]) -> Quantity:
    """The value of an answer that must be exact."""
    assert isinstance(answer, Known), answer
    assert isinstance(answer.value, Quantity)
    return answer.value


def number(answer: Answer[Reading]) -> Fraction:
    """The number in an exact answer, without its unit."""
    return exact(answer).value


def about(answer: Answer[Reading], places: int = 3) -> float:
    """An approximate answer, rounded as the edition prints it. An exact answer fails."""
    assert isinstance(answer, Approximate), answer
    assert isinstance(answer.value, Quantity)
    return round(float(answer.value.value), places)


def close(answer: Answer[Reading], places: int = 3) -> float:
    """Any numerical answer, rounded as the edition prints it."""
    assert isinstance(answer, (Known, Approximate)), answer
    assert isinstance(answer.value, Quantity)
    return round(float(answer.value.value), places)
