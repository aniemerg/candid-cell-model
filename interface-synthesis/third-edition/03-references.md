# Follow a molecule through a change

*Third edition. [Second edition of this page](../second-edition/03-references.md). The Python comes from [`examples/ch03_references`](../../python-framework/examples/ch03_references/).*

An RNA has four surviving residues in the order a, b, c, d from one end. A colleague publishes “the mark is on the third residue.” You remove the first residue. Which residue carries the mark now?

The answer depends on whether that phrase recorded an observation, named a molecule, or defined a rule about a position. Write the difference where the next author can see it.

```python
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
```

| Question | Opening | After detaching a | After also detaching b |
| --- | --- | --- | --- |
| Which attached residue bears the mark? | c | c | c |
| Which residue currently occupies slot 3? | c | d | No such slot |
| Which residue was reported at opening? | c | c | c |
| What is the marked residue’s current rank? | 3 | 2 | 1 |

Asking the four questions of `R`, `after_a` and `after_b` gives this table. The three references are three kinds of Python. `bearer` is a name. `third_now` is a function of the current chain. `first_report` is a value computed once.

A compact sequence representation can publish the correspondence between old and new positions. Naming every atom separately would be expensive. What matters here is the ability to follow c. A later rule detaching c needs to say whether a mark persists on detached material, what happens to a bound partner, and whether a pending wait survives.

## Give the moving reference a clock

In the [first timed reading](../behavior/stage-a/work/A/03/draft-01.md) the end loses one residue every 0.8 T. A hypothetical reader needs 0.4 T with the same marked residue first. It releases on detachment. The evidence motivates sequential loss from a free end. Continued eligibility, the reader and all timing are teaching choices.

- Mark c. It becomes first at 1.6, binds the reader at 2 and departs at 2.4. Reports at 1 and 3 both find the reader free.
- Change only the bearer to d. It becomes first at 2.4, binds at 2.8 and still holds the reader at 3.

The [equation author](../behavior/stage-a/work/B/03/draft-01.md) got the same on-chain answers using elapsed-time variables and switches. One account can follow a detached mark. The other leaves its subsequent fate open. A new reader asking about detached marks would discover the difference immediately.

## A return to the same place can be a new interaction

The [U1 recognition example](../parallel/rounds/R03/R03-D-139-CPX-2392/draft-02.md) supplies a harder test. A recognition record points to a particular duplex. A separate record says whether a stabilizing contact is present on that duplex.

| Recognition | Site | Duplex | What the contact reader can say |
| --- | --- | --- | --- |
| First encounter | a | d₁ | The supplied contact on d₁ supports stabilization |
| Next encounter | b | d₂ | No matching contact was provided |
| Return | a | d₃ | The earlier contact on d₁ cannot establish one on d₃ |

The [first review](../parallel/rounds/R03/R03-D-139-CPX-2392/review-01.md) found that the proposed reader lacked access to a fact it reported. The [recheck](../parallel/rounds/R03/R03-D-139-CPX-2392/review-02.md) follows the actual reference. The correction gives a practical test for the interface. Cover the contributor’s explanatory prose. Starting only from the listed inputs, can the other author reach the exact record their rule reads?

## An address relative to what?

In the [exon junction example](../parallel/rounds/R03/R03-A-043-CPX-682/draft-01.md), a former junction and the associated core can lie on opposite sides of a point of interest. Publishing the junction coordinate alone can reverse a test about the core. Specify the object, landmark, direction, frame and range over which the relation is valid.

Use the same discipline for time. A reference to “the current occupant” follows whoever is present. A reference to “this visit” ends on departure. “The protein seen at opening” can still name the same molecule after a return. These three references are useful simultaneously.

## What Python forced here

- **A reference shows what it follows by what it is.** A name follows the individual. A function of the current state follows the occupant. A value computed at the opening follows the observation.
- **A slot that no longer exists is *inapplicable*.** It is an answer with a reason. It is not an error and not `None`.
- **Detaching returns a new chain.** The earlier chain still exists, so a past observation stays true of its date.
- **A component can demand one kind of reference.** Chapter 1's skeleton asks for an end that follows its position. Wiring any other kind is refused. [D7](../../python-framework/DECISIONS.md#decisions)
- **Not translated.** The timed reader, a return to the same place as a new interaction, and an address relative to a landmark. [G17](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Molecular forms and evidence](02-forms.md) · [Contents](README.md) · [Populations and individuals →](04-populations.md)
