# A job outlives its cell

*Third edition. [Second edition of this page](../second-edition/16-inheritance.md). The Python comes from [`examples/ch16_inheritance`](../../python-framework/examples/ch16_inheritance/).*

A carrier starts a job at 1 s. Its parent cell divides at 2 s. The job is due at 5 s. What should another author write to make it finish in the daughter that inherited the carrier?

This is a wholly fictional software exercise adapted from the [first edition](../first-edition/16-division.md). The times, material, volume split and inheritance rules illustrate the interface. The molecular survey does not establish them as a model of human cell division.

## Start with a claim on one whole piece

```python
@dataclass(frozen=True)
class Job:
    name: str
    subject: str  # the carrier this job follows
    held: int  # pieces claimed into held(subject, job)
    due: Quantity  # exactly once for this job
    # deliver: to the current owner of the subject upon completion
```

```python
def start_job(world: World, name: str, *, carrier: str, due: Quantity) -> World:
    """Claim: take one free piece into held(carrier, job)."""
    owner = world.owner_of(carrier)
    if isinstance(owner, Inapplicable):
        raise ValueError(owner.reason)
    cell = world.cells[owner]
    if cell.free < 1:
        raise ValueError(f"{owner} has no free piece to claim.")
    claimed = replace(cell, free=cell.free - 1, held=cell.held + 1)
    job = Job(name, subject=carrier, held=1, due=due)
    return replace(world, cells={**world.cells, owner: claimed}, jobs=(*world.jobs, job))
```

```python
start = World(
    cells={
        "P": Holdings(
            volume=4 * fL,
            tracer=12 * amol,  # dissolved tracer
            free=6,  # six free pieces, no finished pieces
            carriers=frozenset({"k7"}),  # one carrier
        )
    }
)

# Event: start job J at 1 s. It is due at 5 s, exactly once.
at_1s = start_job(start, "J", carrier="k7", due=5 * s)
```

The four-second duration and completion policy are supplied. No rule derives a division time. At 2 s a scheduled change replaces P with two daughter cells L and R. The run author chooses three separate policies.

| Fact | Just before | L | R | Policy |
| --- | ---: | ---: | ---: | --- |
| Volume in fL | 4 | 1 | 3 | Supplied geometry |
| Tracer in amol | 12 | 3 | 9 | Proportional to volume |
| Concentration in amol/fL | 3 | 3 | 3 | Derived from local holdings |
| Free pieces | 5 | 1 | 4 | Chosen whole allocation |
| Held pieces | 1 | 1 | 0 | Follow the carrier |
| Carrier | k7 | k7 | none | One destination |

Check the total before publishing either daughter. Their tracer amounts sum to twelve. Their total of free, held and finished pieces sums to six. The held piece gets no independent draw. If the carrier’s destination were instead R, the held piece and the unfinished job would both follow it. The split of the five free pieces could stay the same.

```python
# At 2 s a scheduled change replaces P with two daughters. The run author supplies the split.
at_2s = divide(
    at_1s,
    "P",
    into={
        "L": Holdings(
            volume=1 * fL,
            tracer=3 * amol,  # proportional to volume
            free=1,  # a chosen whole allocation
            held=1,  # follows the carrier
            carriers=frozenset({"k7"}),  # one destination
        ),
        "R": Holdings(volume=3 * fL, tracer=9 * amol, free=4),
    },
)
```

`divide` refuses a split whose volumes, tracer or pieces do not sum to the parent's. It refuses a carrier with no destination or with two. It refuses a held piece that does not follow its carrier.

## Follow the pending work

At 5 s find the current owner of k7. If J still holds its piece and remains eligible, convert that held piece to one finished piece in L and retire J. L then has one free and one finished piece. R still has four free. A stored destination of P would be stale. Copying the schedule to both daughters could finish the same job twice.

```python
def complete(world: World, name: str) -> World:
    """Deliver to the current owner of the job's subject, then retire the job."""
    job = next(j for j in world.jobs if j.name == name)
    owner = world.owner_of(job.subject)
    if isinstance(owner, Inapplicable):
        raise ValueError(owner.reason)
    cell = world.cells[owner]
    delivered = replace(cell, held=cell.held - job.held, finished=cell.finished + job.held)
    remaining = tuple(j for j in world.jobs if j.name != name)
    return replace(world, cells={**world.cells, owner: delivered}, jobs=remaining)
```

```python
# At 5 s the job is due. It is delivered to whoever owns k7 now.
at_5s = complete(at_2s, "J")
```

The job is one record in the world. It names its subject, and delivery looks up that subject's current owner. Asking for the holdings of P after the division returns *inapplicable*, which differs from a cell that holds nothing.

Other contracts are possible. A job tied to an intact parent compartment might end at division. That contract must include what happens to reserved material. A job tied to a location might transfer to whichever daughter inherits a particular patch. A new owner alone cannot decide which contract the original author intended.

## Carry references across a change of generation

A sample of P immediately before division refers to the parent. A report after division may aggregate descendants or select a daughter. The reference to current P no longer resolves. Distinguish an empty result in a surviving cell from the absence of that cell. A historical record of which parent once owned k7 remains valid.

For a stochastic split, publish which items move together, which are assigned independently and what totals are fixed. A population expectation of 1¼ pieces in L cannot be used as an inventory of whole objects. Where an output compares sisters, preserve their shared parent and their complementary allocations.

## Restart between division and completion

Save the ownership map, job identity, held piece, remaining conditions, due time, choices already taken and whether the boundary has been settled. A restart at 3 s should neither rerun division nor give J a fresh four seconds. Ask a new author to reconstruct the pending claim from the saved fields alone.

An alternative foundation keeps ownership as intervals. P owns k7 before 2 and L from 2 onward. Resolving the owner at completion gives the same result without rewriting a pending address. The cost is a requirement to detect gaps, overlaps and ties between a change of owner and completion. Both designs should expose the same history to a reader.

## What Python forced here

- **The job belongs to the world, not to a cell.** A division cannot copy it, and a restart finds it once.
- **One delivery contract.** Only “to the current owner of the subject” is written. The chapter's other contracts are not.
- **A stipulated event is a function the author applies.** `start_job`, `divide` and `complete` say what follows if each happens. Nothing schedules them. [D21](../../python-framework/DECISIONS.md#decisions)
- **Not translated.** A stochastic split, ownership kept as intervals, and a restart between division and completion. [G20](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Observation and initialization](15-observations.md) · [Contents](README.md) · [A third contributor →](17-composition.md)
