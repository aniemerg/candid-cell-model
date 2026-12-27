"""Regions and the direct connections between them (chapter 12).

A local connection and its consequences are different facts. This value keeps
the connections. The readers below compute what follows for the whole
structure. Joining returns a new structure and changes nothing in place.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = ["Connections"]


@dataclass(frozen=True)
class Connections:
    regions: frozenset[str]
    links: frozenset[frozenset[str]]

    @staticmethod
    def of(*links: tuple[str, str], alone: tuple[str, ...] = ()) -> Connections:
        """Build from direct connections, plus any regions connected to nothing."""
        regions = {r for link in links for r in link} | set(alone)
        return Connections(frozenset(regions), frozenset(frozenset(link) for link in links))

    def direct(self, a: str, b: str) -> bool:
        """Whether a and b are connected directly."""
        return frozenset((a, b)) in self.links

    def joining(self, a: str, b: str) -> Connections:
        """What follows if a and b gain a direct connection."""
        if a == b or not {a, b} <= self.regions:
            raise ValueError("A connection joins two different regions of this structure.")
        return Connections(self.regions, self.links | {frozenset((a, b))})

    def _parts(self) -> list[set[str]]:
        parts: list[set[str]] = []
        for region in sorted(self.regions):
            touching = [p for p in parts if any(self.direct(region, other) for other in p)]
            merged = {region}.union(*touching)
            parts = [p for p in parts if p not in touching] + [merged]
        return parts

    def reachable(self, a: str, b: str) -> bool:
        """Whether b can be reached from a through any chain of connections."""
        return any({a, b} <= part for part in self._parts())

    def separate_parts(self) -> int:
        """How many parts have no connection between them."""
        return len(self._parts())

    def independent_loops(self) -> int:
        """How many connections could be removed without separating anything."""
        return len(self.links) - len(self.regions) + self.separate_parts()
