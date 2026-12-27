"""Three questions about visitors to the telomeric regions, and what a record can answer."""

from dataclasses import dataclass

from cellmodel import Answer, Known, Unknown, count, distinct, unknown


@dataclass(frozen=True)
class Crossing:
    """One accepted crossing of the outer boundary of the union of the modeled regions.

    A move between two members of the union never leaves it. It is internal and
    is not recorded here.
    """

    visitor: str
    inward: bool


@dataclass(frozen=True)
class Record:
    """What was kept of one history."""

    opening: int | Unknown  # P inventory in the union at the start
    entries: tuple[Crossing, ...]  # accepted outside-to-inside crossings
    departures: tuple[Crossing, ...] | Unknown  # may not have been kept
    complete: bool  # these are the only changes, and coverage is complete
    final: int | Unknown = unknown("No endpoint inventory was requested.")


def entry_count(record: Record) -> Known[int]:
    """Count accepted outside-to-inside crossings."""
    return count(record.entries)


def visitors(record: Record) -> Known[int]:
    """Distinct P identities among those entries."""
    return distinct(record.entries, by=lambda crossing: crossing.visitor)


def final_occupants(record: Record) -> Answer[int]:
    """The final P inventory in the union, or the balance that reconstructs it."""
    if not isinstance(record.final, Unknown):
        return Known(record.final)
    if isinstance(record.departures, Unknown):
        return unknown("The final count lacks departures.", needs="A balance or an endpoint.")
    if isinstance(record.opening, Unknown):
        return unknown("The opening inventory was not supplied.", needs="An opening inventory.")
    if not record.complete:
        return unknown("Other changes may have happened.", needs="Complete coverage.")
    return Known(record.opening + len(record.entries) - len(record.departures))


def reading(history: str, *, keep_departures: bool = True) -> Record:
    """Read the chapter's shorthand. ``+a`` is an entry and ``-a`` a departure. Start empty."""
    moves = [Crossing(step[1:], inward=step[0] == "+") for step in history.split()]
    departures = tuple(m for m in moves if not m.inward)
    return Record(
        opening=0,
        entries=tuple(m for m in moves if m.inward),
        departures=departures if keep_departures else unknown("Only entries survive."),
        complete=True,
    )
