"""The chapter's two invented snapshots of four copies. Every smaller count agrees."""

from cellmodel import Population

from .periplakin import BY

snapshot_I = Population.counting(
    "copies of periplakin in cell P",
    by=BY,  # count by D, F, C jointly
    copies={"a": {"D", "F", "C"}, "b": {"D"}, "c": {"F"}, "d": {"C"}},
    keep=["a"],  # keep an individual reference for a copy with an outstanding claim
)

snapshot_II = Population.counting(
    "copies of periplakin in cell P",
    by=BY,
    copies={"a": {"D", "F"}, "b": {"D", "C"}, "c": {"F", "C"}, "d": set()},
    keep=["a"],
)

# Three eligible copies in one class and one in another.
free_copies = Population.counting(
    "free copies", by=("first",), copies={"w": {"first"}, "x": {"first"}, "y": {"first"}, "z": set()}
)
