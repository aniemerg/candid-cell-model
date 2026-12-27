"""A crossing keeps its two ends together. A reader counts whole routes."""

from collections.abc import Iterable
from dataclasses import dataclass

from cellmodel import (
    Answer,
    Bounded,
    Known,
    Nothing,
    Quantity,
    U,
    Unknown,
    count,
    nothing,
    overlap,
    unknown,
)


@dataclass(frozen=True)
class Place:
    cell: str  # a cell, or the surroundings
    region: str  # a region outside, or a compartment instance inside
    side: str  # which side of the boundary


@dataclass(frozen=True)
class Boundary:
    membrane: str  # the membrane instance
    inside: str  # orientation: the place its inner face looks at


@dataclass(frozen=True)
class Crossing:
    """One completed transfer across one boundary."""

    occurrence: str  # identity
    source: Place
    target: Place
    amount: Quantity  # quantity and unit
    substance: str  # chemical identity
    boundary: Boundary
    interval: tuple[Quantity, Quantity] | Unknown = unknown("The interval was not recorded.")
    carrier: str | Nothing = nothing  # named only if distinguished


def starts_extrasynaptic(place: Place) -> bool:
    return place.cell == "surroundings" and place.region == "extrasynaptic"


def ends_in_presynaptic_cytosol(place: Place) -> bool:
    return place.cell == "presynaptic neuron" and place.region == "cytosol"


def whole_routes(crossings: Iterable[Crossing]) -> Known[int]:
    """Count crossings where source qualifies and target qualifies on the same occurrence."""
    return count(
        crossings,
        where=lambda c: starts_extrasynaptic(c.source) and ends_in_presynaptic_cytosol(c.target),
    )


def whole_routes_from_totals(imports: int, qualifying_starts: int, qualifying_ends: int) -> Bounded[int]:
    """The same question when origins and destinations were recorded as separate totals."""
    return overlap(imports, qualifying_starts, qualifying_ends)


def moved(crossings: Iterable[Crossing], substance: str, *, covered: Iterable[str]) -> Answer[Quantity]:
    """How much of a substance these crossings carried. ``covered`` is what the contribution covers."""
    if substance not in covered:
        return unknown(
            f"This contribution does not cover {substance}.",
            needs="A stated coupling on the same occurrences. Zero would be a stronger claim.",
        )
    total = 0 * U
    for crossing in crossings:
        if crossing.substance == substance:
            total = total + crossing.amount
    return Known(total)
