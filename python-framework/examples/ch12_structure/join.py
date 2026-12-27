"""The same local event in two starting structures."""

from cellmodel import Connections

history_I = Connections.of(("a", "p"), ("q", "b"))
history_II = Connections.of(("p", "a"), ("a", "b"), ("b", "q"))


def join(structure: Connections) -> Connections:
    """The event: p and q gain a direct connection."""
    return structure.joining("p", "q")
