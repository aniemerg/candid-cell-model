# What happens when two processes spend the same material?

*Third edition. [Second edition of this page](../second-edition/10-sharing.md). The Python comes from [`examples/ch10_sharing`](../../python-framework/examples/ch10_sharing/).*

Write two perfectly reasonable rules. The first requests two units of a divisible resource per unit of time. The second requests one. There are four units in stock, no replenishment and a delivery ceiling of two per unit of time.

What work has the second contributor completed by time 3? Knowing that the stock cannot become negative has still left almost every part of the question open.

## Publish demand before spending

```python
class Claimant(Component):
    source = "Fictional teaching accounts A and C. The excerpt supplies no conversion or policy."

    supply: Stock = reads_amount(U)
    work: Stock = reads_amount(U)  # one unit of work is credited for each U granted

    request = parameter(2 * U / T, nonnegative=True)

    use = flow(source=supply, target=work, rate=when(supply > 0, request), publish_total=True)
```

```python
class Pool(Component):
    source = "The owner of the common supply. Capacity and policy are teaching choices."

    supply: Stock = reads_amount(U)

    ceiling = parameter(2 * U / T, nonnegative=True)

    sharing = share(
        supply,
        capacity=when(supply > 0, ceiling),  # 2 U/T while stocked, zero when empty
        grant=proportional,  # multiply each request by min(1, capacity / total requested)
    )
```

These laws come from the fictional [A](../behavior/stage-a/work/A/06/draft-01.md) and [C](../behavior/stage-a/work/C/06/draft-01.md) teaching accounts. The molecular excerpt motivates a cost. It supplies no conversion into U or allocation policy.

The two claimants are two instances of one class. Composed without the pool, the check asks the question this chapter opened with.

```python
cell = Cell("cell", source="Four units in stock, no replenishment. All invented.")
pool = cell.subject("pool", "common supply")
first = cell.subject("first", "first contributor")
second = cell.subject("second", "second contributor")
supply = cell.stock(pool, "material", U)
work_1 = cell.stock(first, "work", U)
work_2 = cell.stock(second, "work", U)

synthesis = Claimant(supply=supply, work=work_1).named("synthesis")
other = Claimant(supply=supply, work=work_2).named("other")

# Two perfectly reasonable rules, and no policy.
no_policy = run(
    compose(cell, synthesis, other),
    label="two claimants, no policy",
    until=3 * T,
    start={supply: 4 * U, work_1: 0 * U, work_2: 0 * U},
    parameters={other.request: 1 * U / T},
)
```

```text
open          unshared-stock
question      How is pool.material divided when other.use and synthesis.use draw on it together?
because       Each requests material from it, and no owner publishes a policy. That the stock cannot go negative leaves the split open.
needed        A sharing policy published for the stock.
```

With both active the scaling factor is ⅔. The rates are 4/3 and 2/3. After one unit of time the pool has two units remaining. It empties at 2. Each contributor has done twice its first interval’s work.

| Start and policy | Work at 1 | Stock at 1 | Work at 3 | First empty |
| --- | --- | ---: | --- | ---: |
| Four, proportional | 4/3 and 2/3 | 2 | 8/3 and 4/3 | 2 |
| Two, proportional | 4/3 and 2/3 | 0 | 4/3 and 2/3 | 1 |
| Four, first claimant has priority | 2 and 0 | 2 | 4 and 0 | 2 |

The priority policy is a second pool. It names the first claimant's flow through a port.

```python
class PriorityPool(Component):
    source = "The same supply with a different policy. The first claimant has priority."

    supply: Stock = reads_amount(U)
    first: Flow = reads_flow(U / T)

    ceiling = parameter(2 * U / T, nonnegative=True)

    sharing = share(supply, capacity=when(supply > 0, ceiling), grant=priority(first))
```

```python
four_proportional = no_policy.with_model(
    compose(cell, synthesis, other, Pool(supply=supply)), label="four, proportional"
)
two_proportional = four_proportional.changing({supply: 2 * U}, label="two, proportional")
four_priority = no_policy.with_model(
    compose(cell, synthesis, other, PriorityPool(supply=supply, first=synthesis.use)),
    label="four, first claimant has priority",
)
```

The package applies each policy to the requests in the supplied state. These are the granted rates at the start. Work and stock at later times need an engine.

```text
start and policy                   synthesis  other
four, proportional                 4/3 U/T    2/3 U/T
two, proportional                  4/3 U/T    2/3 U/T
four, first claimant has priority  2 U/T      0 U/T
empty, proportional                0 U/T      0 U/T
```

Changing only the starting stock leaves earned work identical at 1. Only the larger pool can support further work. Changing only the policy instead leaves the entire stock curve unchanged. A third contributor reading the second claimant’s product can distinguish those policies.

## Let a local limit change someone else’s rate

In [D’s example](../behavior/stage-a/work/D/06/draft-02.md) each user asks for two. The first finishes after earning 1½. Combined delivery is two while the pool exceeds two, one while positive at or below two, and zero when empty. Active users share equally.

- From 0 to 1 each earns one out of the original four. Two remain.
- From 1 to 2 each earns another half. One unit remains. The first claimant has finished.
- From 2 to 3 the second receives the full remaining unit. Its rate has doubled.

Start with two instead. Each earns a half per time from 0 to 2. Both must stop just when the second user previously sped up. This is why finding the next change requires looking at both a shared limit and a contributor’s private stopping point. The contributor must publish a way to find that point, even if the internal reason for it remains private.

## When a fraction is the wrong unit

A grant of ⅔ U/T can drive a continuous flow. A grant of two thirds of a unique cap cannot occupy an intact slot. For discrete work specify whether material accumulates before a job, whether the job reserves an item, what happens to an unused remainder and how simultaneous claims are resolved. The same amount of supplied resource can fund different numbers of completed jobs.

If a solution must respect a ceiling and maximize some objective, publish the objective, feasible set and tie policy. A ceiling alone supplies a bound. Even maximizing total use at two here leaves several feasible splits. A solver returning the first feasible one has made an allocation decision on the author’s behalf. Preserve the range for any unresolved output, including downstream effects.

## What Python forced here

- **Every rate is a request.** A flow out of a stock states demand. `share`, published by the stock's owner, turns requests into grants. Neither claimant changes when the policy changes. [D26](../../python-framework/DECISIONS.md#decisions)
- **The credit is the flow's target.** Each granted unit leaves the supply and enters the claimant's work in one transfer. The notation's `commit` line needs no counterpart, because a flow debits and credits together.
- **A stock with two claimants and no policy is an open finding.** The check reports it from the declarations. Nothing is divided by default.
- **Not computed.** Work and stock at times 1 and 3, and when the pool first empties. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** A contributor's private stopping point that changes another's rate, grants of whole items, and an objective with its feasible set and tie policy. None has a notation block. [G25](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Choices and histories](09-histories.md) · [Contents](README.md) · [Space and transport →](11-space.md)
