# Does the simulator need a step?

*Third edition. [Second edition of this page](../second-edition/18-foundations.md). The Python comes from [`examples/ch19_foundations`](../../python-framework/examples/ch19_foundations/).*

The first edition’s pump reads its fuel once a second. Sodium inside falls from 30 to 13 amol in two seconds. Now let the pump respond continuously. Nothing changes about what moves in a cycle. At two seconds the cell still has approximately 15.557 amol of sodium inside.

A model author should be able to tell whether a different number came from a different law, a numerical approximation, or a change in what was observed.

## Write an entire model as relationships

The [pump chapter](13-physics.md) uses a held rate. Here is a complete alternative for its ion and fuel questions. The unknowns are trajectories over the interval from zero to two seconds. Let A be ATP, N and K the intracellular ions, X accumulated pump cycles and Y returned sodium. Use numerical amounts in amol and time in seconds. All constants are illustrative.

```python
class Pump(Component):
    source = "The pump chapter's ion and fuel questions. All constants are illustrative."

    # The unknowns are trajectories. Each starts at the value given.
    A = variable(amol, start=8)  # ATP
    N = variable(amol, start=30)  # sodium inside
    K = variable(amol, start=60)  # potassium inside
    X = variable(amol, start=0)  # accumulated pump cycles
    Y = variable(amol, start=0)  # returned sodium

    capacity = parameter(6 * amol / s)
    half = parameter(4 * amol)
    back = parameter(2 * amol / s)

    cycles = law(of=X, rate=capacity * A / (half + A))  # dX/dt = 6 A/(4 + A)
    returned = law(of=Y, rate=back)  # dY/dt = 2

    fuel = balance(A + X, 8 * amol)
    sodium = balance(N + 3 * X - Y, 30 * amol)
    potassium = balance(K - 2 * X, 60 * amol)

    outside_sodium = derive(100 * amol - N)
    outside_potassium = derive(100 * amol - K)


pump = Pump()

two_seconds = run(compose(pump), label="pump as relations", until=2 * s)
```

Each row is a relation the solution has to satisfy. There is no instruction to advance the pump first. A contributor can publish a derivative term or a constraint. A solver may choose its own internal steps.

Substitute X = 8 − A and integrate. In numerical units,

```text
A − 8 + 4 ln(A/8) = −6t
N = 30 − 3(8 − A) + 2t
```

For positive A the left side of the first equation increases strictly with A. It tends to negative infinity as A approaches zero and reaches zero at eight. There is exactly one positive answer here. At two seconds it is about 1.85222. Substitution gives N ≈ 15.55667. A reader can check the answer without knowing the method used to find it.

The package makes the part of that check the balances cover. Supply X and Y and it recovers A, N and K. The third row supplies the answer stated above. The package does not integrate the law, so it cannot confirm that 1.85222 is where the trajectory arrives.

```text
supplied X and Y        A             N              K              outside Na     dX/dt
the start: 0 and 0      8 amol        30 amol        60 amol        70 amol        4 amol/s
4 and 2 amol            4 amol        20 amol        68 amol        80 amol        3 amol/s
8 − 1.85222 and 4 amol  1.85222 amol  15.55666 amol  72.29556 amol  84.44334 amol  1.89899 amol/s
```

## Change the numerical step alone

The [earlier paper comparison](../first-edition/13-time.md) uses a left-edge constant-rate approximation. In the middle column a numerical boundary also refreshes the rate. In the last column a physical controller refreshes only on whole seconds, so intermediate numerical steps retain the previous value.

| Step in s | Fresh every step, Na inside at 2 | Sensed once per second |
| --- | ---: | ---: |
| 1 | 13.000 | 13.000 |
| ½ | 14.393 | 13.000 |
| ¼ | 15.002 | 13.000 |
| ⅛ | 15.286 | 13.000 |
| 1/256 | 15.548 | 13.000 |

A solver may refine an approximation to the continuous law. A run requiring one-second sensing must keep that schedule when numerical accuracy changes. A requested observation at 0.4 s should do neither job.

## When equations have several answers

Suppose two authors each supply an adjustable fraction between zero and one. One writes a = 1 − b and the other writes b = 1 − a. Both can be true for every split of one. A reader asking for a + b gets one. A reader asking for a gets the interval from zero to one. Counting two equations and two unknowns would miss that dependence.

Now add a = b. The answer becomes one half each. Impose a = b = 1 instead, keeping the original relations, and no solution exists. A numerical method that failed to converge would establish none of those three outcomes by itself. The interface needs a place to distinguish a proven conflict, non-uniqueness and an unresolved computation.

```python
class Complement(Component):
    source = "One author's relation between two fractions."

    mine: Variable = reads_variable()
    other: Variable = reads_variable()

    relation = balance(mine, 1 - other)


class Equal(Component):
    source = "A third relation: the two fractions are equal."

    left: Variable = reads_variable()
    right: Variable = reads_variable()

    relation = balance(left, right)


class Fixed(Component):
    source = "An imposed value."

    fraction: Variable = reads_variable()

    value = parameter(1)

    relation = balance(fraction, value)
```

```python
fractions = Cell("fractions", source="Two adjustable fractions between zero and one.")
a = fractions.variable("a", low=0, high=1)
b = fractions.variable("b", low=0, high=1)

first = Complement(mine=a, other=b).named("first")  # a = 1 − b
second = Complement(mine=b, other=a).named("second")  # b = 1 − a

two_authors = run(compose(fractions, first, second), label="a = 1 − b and b = 1 − a")

with_equal = two_authors.with_model(
    compose(fractions, first, second, Equal(left=a, right=b)), label="add a = b"
)
both_one = two_authors.with_model(
    compose(
        fractions,
        first,
        second,
        Fixed(fraction=a).named("a_is_one"),
        Fixed(fraction=b).named("b_is_one"),
    ),
    label="impose a = b = 1",
)
with_product = two_authors.with_model(
    compose(fractions, first, second, Product(left=a, right=b)), label="add a × b = ¼"
)
```

Each outcome is a different type of answer.

```text
a = 1 − b and b = 1 − a
  a + b  1
  a      at least 0 and at most 1
add a = b
  a + b  1
  a      1/2
impose a = b = 1
  a + b  inconsistent: a_is_one.relation against b_is_one.relation against second.relation
  a      inconsistent: a_is_one.relation against b_is_one.relation against second.relation
add a × b = ¼
  a + b  unresolved: product.relation is not linear in the unknowns. It needs a solver.
  a      unresolved: product.relation is not linear in the unknowns. It needs a solver.
```

The last case adds a relation that is not linear. The package has no solver for it and says so. It does not report a conflict or a range it has not established.

## Three other ways to organize the same work

| Starting point | What an author writes | What another contributor can depend on |
| --- | --- | --- |
| Individual histories | Named actions, conditional chances, competing claims and persistence | A selected participant and a time within a particular history |
| Probability over configurations | Allowed states, transition rates and weights | A joint distribution. A single realized holder requires an additional selection or conditioning rule. |
| Constraints over histories | Admissible starts and changes, observation restrictions and shared unknowns | All consequences common to the compatible histories, plus ranges or alternative answers elsewhere |

Each can be primary. A constraints author can answer whether a particular combination is possible without selecting a trajectory. A continuous distribution over discrete configurations may carry an intact holder in each configuration. A hybrid account can evolve amounts between abrupt changes. The [receptor comparison](09-histories.md) shows how to test translations.

An author proposing a different foundation can replace the vocabulary throughout. To compare it fairly, name the same question, supplied premises, time meaning and output type. Show how an independent reader could get the answer, and which earlier question stops being expressible. The absent Stage B controls leave the comparative ease of doing this unresolved.

## What Python forced here

- **A start on a value the balances determine is a claim.** A, N and K each have a start and a balance. The check compares them. Supplying N = 31 is reported as an inconsistent start. [D28](../../python-framework/DECISIONS.md#decisions)
- **The `read` lines are `derive`.** Reading outside sodium changes nothing and cannot be assigned.
- **The second block stays as mathematics.** It is derived from the model by substitution and integration. It is not a declaration, so it has no Python.
- **Three outcomes are three types.** `Known` or `Bounded`, `Inconsistent`, and `Unresolved`. Linear balances are decided exactly with fractions. Anything else is unresolved. [D29](../../python-framework/DECISIONS.md#decisions)
- **A question about relations alone has no clock.** `run(model, label=...)` with no `until`.
- **Not computed.** Sodium at two seconds, and the whole table of numerical steps. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** Nonlinear relations, the range of an answer when several unknowns stay free, and the three other foundations in the last table. [G29](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Two ways to write behavior](time.md) · [Contents](README.md) · [Authoring reference →](authoring.md)
