"""Individual events. One vesicle, its receptors and one vacant place."""

from dataclasses import dataclass
from fractions import Fraction

from cellmodel import Chance, Nothing, certain, independently, nothing, uniform

HALF = Fraction(1, 2)

# Chosen once for vesicle V: ½ T or 2 T, equal weights.
delivery_time = uniform((HALF, Fraction(2)))


def willing(receptors: tuple[str, ...]) -> Chance[frozenset[str]]:
    """One attempt for each delivered receptor. Each is independently willing with probability ½."""
    draws = independently({r: uniform((True, False)) for r in receptors})
    return draws.map(lambda drawn: frozenset(r for r, yes in drawn if yes))


def taken_by(together: frozenset[str]) -> Chance[str | Nothing]:
    """One vacant place. If several are willing together, take one uniformly."""
    return uniform(sorted(together)) if together else certain(nothing)


@dataclass(frozen=True)
class History:
    delivered_at: Fraction  # the entire load arrives on patch P together
    attempted_at: Fraction  # ½ T after entry. Each attempt ends even if it fails.
    holder: str | Nothing


def histories(receptors: tuple[str, ...]) -> Chance[History]:
    def after_delivery(at: Fraction) -> Chance[History]:
        return willing(receptors).then(taken_by).map(lambda who: History(at, at + HALF, who))

    return delivery_time.then(after_delivery)


def captured_by(time: Fraction | int, receptors: tuple[str, ...]) -> Fraction:
    """The chance that the place is filled by this time."""
    return histories(receptors).probability(
        lambda h: h.attempted_at <= time and h.holder is not nothing
    )


def won_by(receptor: str, receptors: tuple[str, ...]) -> Fraction:
    """The chance that this receptor ends up holding the place."""
    return histories(receptors).probability(lambda h: h.holder == receptor)
