"""Name the inventory once. Views of it answer different questions and create no copies."""

from dataclasses import dataclass
from enum import Enum

from cellmodel import Known, count, distinct


class Holder(Enum):
    FREE = "free"
    RESERVED = "reserved by a job"
    INCORPORATED = "incorporated in an assembly"
    OTHER_USE = "other use"


@dataclass(frozen=True)
class Protein:
    name: str  # one physical copy
    type: str  # its accession


@dataclass(frozen=True)
class Cap:
    name: str
    contains: tuple[Protein, ...]
    holder: Holder = Holder.FREE  # a single holder at any time
    intact: bool = True


@dataclass(frozen=True)
class Inventory:
    """Everything in one run. The modeler supplies how many of each exist."""

    caps: tuple[Cap, ...]
    loose: tuple[Protein, ...] = ()  # copies outside all caps and other holdings


def intact_available(inventory: Inventory) -> Known[int]:
    """Caps whose holder is free and whose parts remain intact."""
    return count(inventory.caps, where=lambda cap: cap.holder is Holder.FREE and cap.intact)


def loose(inventory: Inventory, type: str) -> Known[int]:
    """Individual copies of a type outside all intact caps and other holdings."""
    return count(inventory.loose, where=lambda protein: protein.type == type)


def total(inventory: Inventory, type: str) -> Known[int]:
    """Count each physical copy once, including contained copies."""
    contained = [protein for cap in inventory.caps for protein in cap.contains]
    return distinct(
        [*contained, *inventory.loose],
        by=lambda protein: protein.name,
        where=lambda protein: protein.type == type,
    )
