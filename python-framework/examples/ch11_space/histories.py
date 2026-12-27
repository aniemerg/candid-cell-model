"""The chapter's five fictional transfers, with two different sets of destinations."""

from cellmodel import U

from .crossings import Boundary, Crossing, Place

membrane = Boundary("presynaptic plasma membrane", inside="presynaptic neuron")

extrasynaptic = Place("surroundings", "extrasynaptic", side="outside")
other_outside = Place("surroundings", "other outside", side="outside")
presynaptic_cytosol = Place("presynaptic neuron", "cytosol", side="inside")
other_inside = Place("other cell", "cytosol", side="inside")


def crossing(name: str, start_qualifies: bool, end_qualifies: bool) -> Crossing:
    return Crossing(
        occurrence=name,
        source=extrasynaptic if start_qualifies else other_outside,
        target=presynaptic_cytosol if end_qualifies else other_inside,
        amount=1 * U,
        substance="glutamate",
        boundary=membrane,
    )


history_I = (
    crossing("a", True, True),
    crossing("b", True, True),
    crossing("c", True, False),
    crossing("d", False, True),
    crossing("e", False, True),
)

history_II = (
    crossing("a", True, True),
    crossing("b", True, True),
    crossing("c", True, True),
    crossing("d", False, True),
    crossing("e", False, False),
)
