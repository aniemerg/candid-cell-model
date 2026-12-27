# What did the observer actually see?

*Third edition. [Second edition of this page](../second-edition/15-observations.md). The Python comes from [`examples/ch15_observations`](../../python-framework/examples/ch15_observations/).*

The same experimenter writes down “three arrivals” twice. In one record the three arrivals belong to two visitors. In another, three different visitors arrived and one left. Does either statement tell you how many molecules are present now?

## Define the observation before the storage

The [GNL3L correction](../parallel/rounds/R03/R03-B-085-Q9NVN8/draft-02.md) separates a regulator from a hypothetical visitor P named through a process input. A reporter refers to the union of the modeled telomeric regions. Specify that crossing between two members of this union without leaving it is internal.

```python
@dataclass(frozen=True)
class Crossing:
    """One accepted crossing of the outer boundary of the union of the modeled regions.

    A move between two members of the union never leaves it. It is internal and
    is not recorded here.
    """

    visitor: str
    inward: bool


@dataclass(frozen=True)
class Record:
    """What was kept of one history."""

    opening: int | Unknown  # P inventory in the union at the start
    entries: tuple[Crossing, ...]  # accepted outside-to-inside crossings
    departures: tuple[Crossing, ...] | Unknown  # may not have been kept
    complete: bool  # these are the only changes, and coverage is complete
    final: int | Unknown = unknown("No endpoint inventory was requested.")


def entry_count(record: Record) -> Known[int]:
    """Count accepted outside-to-inside crossings."""
    return count(record.entries)


def visitors(record: Record) -> Known[int]:
    """Distinct P identities among those entries."""
    return distinct(record.entries, by=lambda crossing: crossing.visitor)


def final_occupants(record: Record) -> Answer[int]:
    """The final P inventory in the union, or the balance that reconstructs it."""
    if not isinstance(record.final, Unknown):
        return Known(record.final)
    if isinstance(record.departures, Unknown):
        return unknown("The final count lacks departures.", needs="A balance or an endpoint.")
    if isinstance(record.opening, Unknown):
        return unknown("The opening inventory was not supplied.", needs="An opening inventory.")
    if not record.complete:
        return unknown("Other changes may have happened.", needs="Complete coverage.")
    return Known(record.opening + len(record.entries) - len(record.departures))
```

Start empty. Read + as entry and − as departure. The histories are teaching examples.

| Record | Entries | Distinct visitors | Final occupants |
| --- | ---: | ---: | ---: |
| +a +b +c | 3 | 3 | 3 |
| +a +b +c −c | 3 | 3 | 2 |
| +a −a +a +b | 3 | 2 | 2 |

The three functions return the numbers in this table for the three histories. When only the entry records from the first two histories survive, the final count cannot be reconstructed. `final_occupants` then returns an unknown value that names what is missing. The type checker makes the author face that case: `len(record.departures)` is an error until the missing record has been ruled out. The [first judgment](../parallel/rounds/R03/R03-B-085-Q9NVN8/review-01.md) caught exactly this missing input. A later reader could request the endpoint inventory directly. Full history is one solution among several.

## Initial state is a separate contribution

A model specifies what can exist. A run selects a cell and supplies its initial state. Observations constrain that choice through a relationship between the simulated quantity and the recorded signal.

Suppose each of five visitors present is independently detected with probability 0.4. No false positives occur. The expected signal is two visitors. The probability of recording zero is 0.6⁵, about 7.8%. If the detector covers none of the relevant region, zero is uninformative under this model. If every copy is observed perfectly across the entire region, zero excludes all five. The [initialization exercise](../first-edition/15-observation.md) shows why an observation needs an explicit coverage claim.

When two fits remain possible, retain both starts with their common restrictions, choose a documented teaching start, or provide weights with grounds. The measurement alone does not authorize drawing a different starting population for each reader.

## Give comparisons a denominator

In [CPX-26720](../parallel/rounds/R03/R03-D-118-CPX-26720/draft-01.md), the reported reduction in association leaves a denominator open. Suppose a reference has ten eligible intermediates, six occupied. A comparison has five, three occupied. Total association halved. The occupied fraction stayed at 60%. An alternative with ten intermediates and three occupied has the same final total and a different occupancy fraction. If no intermediates exist, an occupancy fraction is undefined. State whether a comparison uses the same cohort across time or selects a fresh denominator in each cell.

## Return the most informative answer available

| Result | Example | What the author can do |
| --- | --- | --- |
| Known zero | Complete count of free intact parts gives none | Use zero while that inventory is valid |
| Unknown value | Final count lacks departures | Supply a balance or endpoint |
| Bounded result | At least two and at most three qualifying crossings | Propagate the bounds through the next rule |
| Inapplicable | A property defined on a closed pair is requested while it is open | Change the question or give a new definition |
| Lost resolution | Only a whole-window total is stored | Request a profile in a new run |
| Inconsistent | Two components fix the same stock to different values at the same time | Identify the conflicting declarations |
| Computation unresolved | A joint procedure found no answer without proving impossibility | Retain the unresolved status and any independent checks |

Each row of that table is its own type. A function that receives an answer must handle every kind. Leaving one out is a type error.

```python
def what_the_author_can_do(answer: Answer[int]) -> str:
    match answer:
        case Known(value=0):
            return "Use zero while that inventory is valid."
        case Known():
            return "Use the value."
        case Unknown():
            return "Supply a balance or endpoint."
        case Bounded():
            return "Propagate the bounds through the next rule."
        case Inapplicable():
            return "Change the question or give a new definition."
        case LostResolution():
            return "Request a profile in a new run."
        case Inconsistent():
            return "Identify the conflicting declarations."
        case Unresolved():
            return "Retain the unresolved status and any independent checks."
        case _:
            assert_never(answer)
```

The [closed-pair comparison](../parallel/rounds/R03/synthesis-070/examples.md) shows that even an exact change can coexist with an unknown absolute value. Store that relation. Reports are passive by default. If observing displaces a client, consumes a molecule or alters eligibility, write a separate intervention with its own timing and effects.

## What Python forced here

- **A question about a supplied record is a typed function.** It reads a record class whose fields are what was kept. The type checker confirms it uses only those fields. [D19](../../python-framework/DECISIONS.md#decisions)
- **A missing record has a type.** `departures` is a tuple of crossings or `Unknown`. Python's `None`, `0` and an exception would each merge two rows of the answer table.
- **One `Unknown`.** A starting value that was not supplied and an answer that cannot be reconstructed are the same type, with a reason and what would supply it. [D2](../../python-framework/DECISIONS.md#decisions)
- **Not translated.** The detection model, the denominators of a comparison, and an observation that disturbs what it reads. [G13](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Frames and forces](14-motion.md) · [Contents](README.md) · [Division and inheritance →](16-inheritance.md)
