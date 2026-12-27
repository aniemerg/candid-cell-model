"""One completed passage, read by a chemistry account and an electrical account."""

from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Passage:
    """Passage J. One calcium ion from outside to the cytosol. The identity is shared."""

    name: str
    charge: int = +2  # elementary charges carried by one Ca²⁺


@dataclass(frozen=True)
class Calcium:
    """Whole ions on each side."""

    outside: int
    cytosol: int


def after(passage: Passage, before: Calcium) -> Calcium:
    """The effect. Outside loses one and the cytosol gains one, together and once."""
    if before.outside < 1:
        raise ValueError(f"No ion outside for passage {passage.name} to carry.")
    return replace(before, outside=before.outside - 1, cytosol=before.cytosol + 1)


def inward_charge(passage: Passage) -> int:
    """Derived from the passage. Elementary charges carried inward."""
    return passage.charge


def outward_charge(passage: Passage) -> int:
    """A second reader with the opposite sign convention. It moves nothing."""
    return -inward_charge(passage)


J = Passage("J")
