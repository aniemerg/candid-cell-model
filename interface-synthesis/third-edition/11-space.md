# Where did the material go?

*Third edition. [Second edition of this page](../second-edition/11-space.md). The Python comes from [`examples/ch11_space`](../../python-framework/examples/ch11_space/).*

A glutamate reader wants to count reuptake events with a particular origin and destination. You know that five imports happened. Three started in the qualifying region and four ended in the qualifying compartment. How many took the whole route?

## A crossing has two ends

The [SLC1A2 reading](../parallel/rounds/R03/R03-B-102-P43004/draft-01.md) distinguishes extrasynaptic origin and presynaptic cytosolic destination. Use the same five fictional transfers to answer every inventory and route query.

| Crossing | Qualifying start | Qualifying end in history I | Qualifying end in history II |
| --- | --- | --- | --- |
| a | Yes | Yes | Yes |
| b | Yes | Yes | Yes |
| c | Yes | No | Yes |
| d | No | Yes | Yes |
| e | No | Yes | No |

Both histories move the same amount from the broad outside pool to the broad inside pool. If each crossing carries one unit, outside falls from seven to two and inside rises from one to six. The specific reader counts two events in I and three in II. Origins and destinations recorded as separate totals constrain the answer to that range.

```python
@dataclass(frozen=True)
class Place:
    cell: str  # a cell, or the surroundings
    region: str  # a region outside, or a compartment instance inside
    side: str  # which side of the boundary


@dataclass(frozen=True)
class Boundary:
    membrane: str  # the membrane instance
    inside: str  # orientation: the place its inner face looks at


@dataclass(frozen=True)
class Crossing:
    """One completed transfer across one boundary."""

    occurrence: str  # identity
    source: Place
    target: Place
    amount: Quantity  # quantity and unit
    substance: str  # chemical identity
    boundary: Boundary
    interval: tuple[Quantity, Quantity] | Unknown = unknown("The interval was not recorded.")
    carrier: str | Nothing = nothing  # named only if distinguished


def starts_extrasynaptic(place: Place) -> bool:
    return place.cell == "surroundings" and place.region == "extrasynaptic"


def ends_in_presynaptic_cytosol(place: Place) -> bool:
    return place.cell == "presynaptic neuron" and place.region == "cytosol"


def whole_routes(crossings: Iterable[Crossing]) -> Known[int]:
    """Count crossings where source qualifies and target qualifies on the same occurrence."""
    return count(
        crossings,
        where=lambda c: starts_extrasynaptic(c.source) and ends_in_presynaptic_cytosol(c.target),
    )
```

`whole_routes` returns 2 for history I and 3 for history II. When origins and destinations were kept only as separate totals, the same question has a bounded answer. `whole_routes_from_totals(5, 3, 4)` is at least 2 and at most 3.

```python
def whole_routes_from_totals(imports: int, qualifying_starts: int, qualifying_ends: int) -> Bounded[int]:
    """The same question when origins and destinations were recorded as separate totals."""
    return overlap(imports, qualifying_starts, qualifying_ends)
```

The [independent reading](../parallel/rounds/R03/R03-C-102-P43004/draft-01.md) asks about coupled sodium movement. A specified coupling can supply a sodium debit and credit on that same occurrence. If the contribution covers glutamate only, sodium movement is unresolved. Assigning it zero would make a stronger claim.

```python
def moved(crossings: Iterable[Crossing], substance: str, *, covered: Iterable[str]) -> Answer[Quantity]:
    """How much of a substance these crossings carried. ``covered`` is what the contribution covers."""
    if substance not in covered:
        return unknown(
            f"This contribution does not cover {substance}.",
            needs="A stated coupling on the same occurrences. Zero would be a stronger claim.",
        )
    total = 0 * U
    for crossing in crossings:
        if crossing.substance == substance:
            total = total + crossing.amount
    return Known(total)
```

## Choose the spatial resolution the readers need

For an inventory by organelle, named compartments may suffice. For contacts, supply adjacency. For location relative to a moving surface, supply a coordinate frame and a correspondence over time. For a concentration field, supply an amount distribution, geometry, boundary conditions and how each sensor samples it.

Consider the [three-region example](../first-edition/08-space.md). A pocket initially contains 16 amol. The neighboring region has volume 2 fL and the deeper region has volume 8 fL. Both initially contain none. In the first second four amol enter the near region. In the second, one enters it and one travels onward. These transfers are supplied for this check.

| Time | Pocket | Near | Deep | Near concentration | Deep concentration |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 s | 16 | 0 | 0 | 0 | 0 |
| 1 s | 12 | 4 | 0 | 2 mM | 0 |
| 2 s | 11 | 4 | 1 | 2 mM | 0.125 mM |

At 2 s a merged cytosolic region has 5 amol in 10 fL, or 0.5 mM. A hypothetical response above 1 mM is active near the boundary and inactive deeper in the cell. The merged concentration misses the local response. A smaller time step cannot recover a location that was never represented.

## Exchange across one boundary

In [one mitochondrial example](../parallel/rounds/R03/R03-A-140-P05141/draft-01.md), map the relative sides to intermembrane space and matrix. The model supplies this mapping, a single mitochondrion and a completed exchange. ATP counts on the two sides change from (3, 2) to (2, 3). ADP counts change from (1, 4) to (2, 3). Matrix ATP rises by one even though the matrix nucleotide total stays six. Make the two legs a single accepted change if the model requires them together.

A second [transporter reading](../parallel/rounds/R03/R03-D-125-CPX-8186/draft-01.md) has an inward-facing state that remains occluded. Keep orientation, accessibility, occupancy and completed transfer distinct. A cargo can face its destination while a downstream reader there still cannot use it.

## What Python forced here

- **The published crossing is a record class.** Its fields are the promise to readers. A reader that uses a field the class lacks does not type-check.
- **“On the same occurrence” is one argument.** Both tests are applied to one crossing. A reader given two separate totals has no crossing to test, and gets a range.
- **Coverage is stated.** `moved` is told which substances the contribution covers. An uncovered substance is unknown. It is never zero.
- **Two place names were invented.** The edition's table says only whether an end qualifies. The examples call the others “other outside” and “other cell”.
- **Not translated.** Adjacency, coordinate frames, concentration fields and the two legs of an exchange as one accepted change. [G14](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Shared resources](10-sharing.md) · [Contents](README.md) · [Changing structures →](12-structure.md)
