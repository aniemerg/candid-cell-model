# Can I replace the molecules with counts?

*Third edition. [Second edition of this page](../second-edition/04-populations.md). The Python comes from [`examples/ch04_populations`](../../python-framework/examples/ch04_populations/).*

A junction model needs to know how many periplakin copies meet three conditions at once. You already keep the total for each condition. You even keep every pairwise overlap. Can you throw away the individual copy records?

## The four-copy test

The [periplakin author](../parallel/rounds/R03/R03-B-046-O60437/draft-03.md) offers two invented snapshots. Four copies are named a through d. D means present at a particular desmosome, F means meeting a chosen intermediate-filament colocalization criterion, and C means bound to a cadherin. Treat the conditions as independently reported observations on the same copies.

| Selection | Snapshot I | Snapshot II | Counts I and II |
| --- | --- | --- | --- |
| D | a, b | a, b | 2 and 2 |
| F | a, c | a, c | 2 and 2 |
| C | a, d | b, c | 2 and 2 |
| D and F | a | a | 1 and 1 |
| D and C | a | b | 1 and 1 |
| F and C | a | c | 1 and 1 |
| **D and F and C** | **a** | **none** | **1 and 0** |

The six smaller counts admit either answer. Even the single qualifying copy in I is only a candidate for mechanical work. The observations supply no force law.

## Describe a population by what can still happen

```python
snapshot_I = Population.counting(
    "copies of periplakin in cell P",
    by=BY,  # count by D, F, C jointly
    copies={"a": {"D", "F", "C"}, "b": {"D"}, "c": {"F"}, "d": {"C"}},
    keep=["a"],  # keep an individual reference for a copy with an outstanding claim
)
```

```python
def with_all_three(copies: Population) -> Known[int]:
    """Number with D and F and C."""
    return copies.number("D", "F", "C")


def bind(copies: Population, *, D: bool, F: bool, copy: str | None = None) -> Population:
    """Binding on a copy moves one count from its (D, F, false) class to its (D, F, true) class."""
    held = {name for name, met in (("D", D), ("F", F)) if met}
    return copies.move_one(frm=held, to=held | {"C"}, copy=copy)
```

There are at most eight Boolean classes. Empty classes may be omitted when the table is complete. Within a class the model promises that exchanging two anonymous copies leaves the future rules and requested answers unchanged. If a new contributor wants the fate of a particular copy, give that copy an identity before aggregating it away. Count named and anonymous holdings disjointly or explicitly mark the named ones as a subset.

Here the named copies are a subset of the counts. `with_all_three` returns 1 for snapshot I and 0 for snapshot II, while all six smaller counts agree. In snapshot II, `bind(snapshot_II, D=True, F=True)` is refused: the only copy in that class is the named copy a, so the author must say `copy="a"`.

Consider a contributor that selects a free copy uniformly. Three eligible copies in one class and one in another give class probabilities ¾ and ¼. Choosing uniformly among the two populated rows would favor the second class. `chance_by_class()` weights each class by the copies it holds and returns ¾ and ¼. Refining a row into two identical descriptions must leave the probability of choosing each physical copy unchanged.

## Test the next change and the history

Suppose the summary retains four marks across two sites. In one cell the sites have one and three. In the other they have two and two. Stipulate a removal from a triply marked site in the first cell, or a doubly marked site in the second. Both end with one and two.

| Reader | First history | Second history |
| --- | ---: | ---: |
| Marks removed | 1 | 1 |
| Doubly marked sites at the end | 1 | 1 |
| Change in doubly marked site count | +1 | −1 |

The [KDM4F reading](../parallel/rounds/R03/R03-B-041-A0A1W2PPD8/draft-01.md) supports the conditional distinction. It supplies no waiting law. If the next contributor only needs the number of marks removed, the smaller account works for these histories. For an author asking whether the intermediate population grew, retain the initial distribution or accumulate the signed changes by class.

## What if we never knew the overlap?

For a complete set of ten copies, suppose six meet one condition and seven a second. At least three copies meet both, and at most six do. An activity needing two distinct qualifying copies has enough candidates under every arrangement. A request for five depends on the unknown overlap. No random distribution is implied.

`overlap(10, 6, 7)` returns that range. The next rule carries it forward.

```python
def enough(candidates: Bounded[int], needed: int) -> Answer[bool]:
    """Whether an activity that needs ``needed`` distinct qualifying copies has them."""
    if candidates.low >= needed:
        return Known(True)
    if candidates.high < needed:
        return Known(False)
    return unknown("It depends on the overlap, which was never recorded.", needs="The joint count.")
```

Keep the restriction on the shared population. Two readers cannot each pick a different overlap and call the results one cell. Even pairwise feasibility can fail to establish a joint arrangement, as the [three requests in IL12RB2](../parallel/rounds/R03/R03-B-026-Q99665/draft-01.md) demonstrate. A framework may store assignments, counts, or equations over counts. The test is whether one arrangement satisfies all the claims made together.

## What Python forced here

- **A class is the set of conditions a copy meets.** An empty class is simply absent from the counts.
- **Named copies are a subset.** The edition allows disjoint counts or a marked subset. Python needed one. [D20](../../python-framework/DECISIONS.md#decisions)
- **A change is a function from one population to the next.** It says what follows if the change happens. It has no law and no clock.
- **Not translated.** The marks spread across two sites, and whether three requests can be met by one arrangement. [G16](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Changing references](03-references.md) · [Contents](README.md) · [Assemblies and access →](05-assemblies.md)
