"""Three references to "the third residue", and what each follows when the chain changes."""

from dataclasses import dataclass

from cellmodel import Inapplicable


@dataclass(frozen=True)
class Chain:
    """Residues attached in order from one end, and the material already detached."""

    attached: tuple[str, ...]
    detached: tuple[str, ...] = ()

    def position(self, slot: int) -> str | Inapplicable:
        """Whoever occupies a slot now."""
        if 1 <= slot <= len(self.attached):
            return self.attached[slot - 1]
        return Inapplicable("No such slot.")

    def rank(self, residue: str) -> int | Inapplicable:
        """Where one particular residue is now."""
        if residue in self.attached:
            return self.attached.index(residue) + 1
        return Inapplicable(f"{residue} is no longer attached.")

    def detach_first(self) -> "Chain":
        """The first residue moves to detached material. The others keep identity and properties."""
        first, *rest = self.attached
        return Chain(tuple(rest), (*self.detached, first))


R = Chain(("a", "b", "c", "d"))  # the state

bearer = "c"  # the mark follows this residue, wherever it goes


def third_now(chain: Chain) -> str | Inapplicable:
    """Follows whoever occupies slot 3 at the moment of reading."""
    return chain.position(3)


first_report = R.position(3)  # recorded at the opening, and unchanged by anything later

after_a = R.detach_first()  # the event: detach a
after_b = after_a.detach_first()  # and then b
