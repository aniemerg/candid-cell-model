# A membrane can change without a count changing

*Third edition. [Second edition of this page](../second-edition/12-structure.md). The Python comes from [`examples/ch12_structure`](../../python-framework/examples/ch12_structure/).*

An author adds a local membrane connection. A reader counting separate regions reports no change. Did the author’s rule fail?

## Track a local connection and its consequences

Two [independent](../parallel/rounds/R03/R03-B-099-Q8WXF7/draft-01.md) [ATL1 readings](../parallel/rounds/R03/R03-D-099-Q8WXF7/draft-01.md) distinguish fusion activity, ER organization and the actual occurrence being described. The following graph is a teaching representation. The same local event joins p and q in each start. Initially p connects to a and q connects to b.

```python
history_I = Connections.of(("a", "p"), ("q", "b"))
history_II = Connections.of(("p", "a"), ("a", "b"), ("b", "q"))


def join(structure: Connections) -> Connections:
    """The event: p and q gain a direct connection."""
    return structure.joining("p", "q")
```

| What the reader counts | I | II |
| --- | ---: | ---: |
| New direct connections | 1 | 1 |
| Connected regions | 2 → 1 | 1 → 1 |
| Independent loops | 0 → 0 | 0 → 1 |

A cargo rule that can only cross from p directly to q acquires a new option in both histories. A rule asking whether q is reachable at all changes its answer only in I. `Connections` answers every row of the table and both cargo questions, with `direct`, `reachable`, `separate_parts` and `independent_loops`. Neither reader can infer an amount of fuel spent from those counts. The author must also specify which materials the connection admits and how long it persists.

## An opening can end before a compartment does

In the [vesicle exercise](../first-edition/11-structure.md), v17 starts with ten cargo molecules and two membrane markers. The target surface has five markers. An inspection names v17 at 3 s. Compare two possible changes before that time.

| Question | Full merger with complete release | Opening that passes four and closes |
| --- | --- | --- |
| Newly outside | 10 | 4 |
| Cargo inside v17 | No such lumen | 6 |
| Markers on target surface | 7 | 5 |
| Future inspection of v17 | Cancel, recording the reason | Still valid |

An empty lumen would be a third state. Keep the distinction between an object that remains with zero cargo, an object that disappeared and an object the reader cannot currently inspect.

For a sustained opening keep a connection with a lifetime. A transfer can debit the lumen several times within that lifetime. At closure, say what happens to pending transfers. A new opening creates a new opportunity only for readers that depend on that boundary.

## A perfect transfer curve can still be insufficient

In [the granule example](../behavior/stage-a/work/D/05/draft-01.md), four units cross at two units per T from ½ to 2½. A recipient takes one unit the first time a unit has crossed in each opening. It has room for two.

- One uninterrupted opening gives uptake at 1 only.
- Close and reopen at 1½ with no change in transfer rate. The recipient acts at 1 and again at 2.

Every observation of cumulative crossing agrees. To express the recipient, publish the opening identity and how much has crossed since it began. Record the order of close and reopen even when they share a timestamp. An additional reader driven by concentration alone can ignore those identities.

## What exactly detached?

In the [COPI example](../parallel/rounds/R03/R03-C-194-CPX-7970/draft-01.md), the loss of a particular coat’s association with a vesicle says which link ended. It leaves the integrity of the coat itself, other coats and the fate of the cargo to separate rules. In the [COPII pair](../parallel/rounds/R03/R03-A-146-CPX-2360/draft-01.md), the inner cargo attachment at I can persist while the outer position facing I changes. The [second author](../parallel/rounds/R03/R03-D-146-CPX-2360/draft-01.md) represents this by relative positions. A single flag called “coated” cannot answer both questions.

When a structure changes, publish what persisted, what moved, what ended and which old addresses have new counterparts. Require every live reference to have a fate. Preserve past observations under their original identities.

## What Python forced here

- **The author writes the local connection.** Separate parts and independent loops are computed from the whole structure.
- **Joining returns a new structure.** The structure before the event is still there for a reader who asks about the past.
- **Not translated.** What a connection admits, how long it lasts, an opening with its own identity, and the fate of each thing that detaches. [G19](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Space and transport](11-space.md) · [Contents](README.md) · [Charge and voltage →](13-physics.md)
