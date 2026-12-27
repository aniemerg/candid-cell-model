# Did the cargo move, or did the landmark move?

*Third edition. [Second edition of this page](../second-edition/14-motion.md). The Python comes from [`examples/ch14_motion`](../../python-framework/examples/ch14_motion/).*

Two authors report one vesicle near a membrane landmark at the beginning and one at the end. Can the motor author claim a delivery?

The [MYO1A example](../parallel/rounds/R03/R03-B-103-Q9UBC5/draft-01.md) separates motion of the cargo from motion of the measuring region. Its [other reading](../parallel/rounds/R03/R03-D-103-Q9UBC5/draft-01.md) also distinguishes the product form supported at a location from the form, if any, supported for activity there. The association with a localization process alone supplies no trajectory.

## Publish the frame of a measurement

Here is a new paper example in abstract length units L. Use one axis in a common cell frame. A sensor selects each vesicle within one unit of a landmark, including equality. At the start the landmark is at zero, v is at zero and w at four.

| End state | v | w | Landmark | Sensor sees |
| --- | ---: | ---: | ---: | --- |
| No motion | 0 | 4 | 0 | v |
| Vesicles exchange positions | 4 | 0 | 0 | w |
| Only the landmark moves | 0 | 4 | 4 | w |
| Entire region translates | 4 | 8 | 4 | v |

The sensor count is one in every row. A change in occupant identity still leaves the cause of the change open. The last row preserves both relative distances even though neither absolute position stayed fixed. Seeing v twice does not establish uninterrupted residence. If the intervening path matters, publish it or publish the crossings needed by that reader.

## From a path to a mechanical contribution

Now give the author a way to make motion happen. The following is a schematic mechanical example. It makes no quantitative claim about MYO1A. The moving object, force scale, friction and capture rule are invented.

```python
L = unit("L")  # an abstract length
force = unit("force")  # an abstract force


class Transport(Component):
    source = "The moving object, force scale, friction and capture rule are invented."

    cargo: Subject = role("moving object")
    receiver: Subject = role("waiting receiver")

    position = quantity(on=cargo, unit=L)  # x on a fixed track
    moving = flag(on=cargo)
    holder = published(choice(on=cargo, one_of=(nothing, receiver)))

    drag = parameter(2 * force * T / L)
    load = parameter(1 * force)  # the opposing load, an input the run may change
    drive = parameter(5 * force)  # while moving

    velocity = variable(L / T)

    force_balance = balance(drive - load - drag * velocity, during=moving)  # equals zero
    travel = law(of=position, rate=velocity, until=position >= 4 * L)
    arrival = event(
        when=moving & (position >= 4 * L),  # x first reaches 4 L
        sets=[holder.to(receiver), moving.to(False)],  # transfer the object and end motion
    )
```

```python
cell = Cell("track", source="One axis in a common cell frame.")
cargo = cell.subject("cargo", "moving object")
receiver = cell.subject("receiver", "waiting receiver")

transport = Transport(cargo=cargo, receiver=receiver)

light_load = run(
    compose(cell, transport),
    label="load 1",
    until=5 * T,
    start={transport.position: 0 * L, transport.moving: True, transport.holder: nothing},
)
heavy_load = light_load.with_parameters({transport.load: 3 * force}, label="load 3")
```

The package solves the force balance for the velocity in the supplied state. Arrival times need an engine.

```text
run     velocity from the force balance
load 1  2 L/T
load 3  1 L/T
```

Here we neglect inertia and consider only loads smaller than the drive. Force balance gives a speed of 2 L/T, so the receiver acquires the object at 2 T. Change only the load to three. Speed becomes 1 L/T, and transfer occurs at 4 T. A process asking to use that object at 3 can act only in the first history. A reader can compute drive work up to arrival as force times distance. Calling that work an ATP debit would require an additional conversion law.

If the receiver also moves, define contact by the separation of two positions in the same frame. A receiver starting at 4 L and moving away at 1 L/T meets the first cargo at 4 T. With the larger load the separation stays four. A cached arrival date calculated for a fixed receiver is now wrong.

## Combine physical descriptions with care

A mechanics contributor may provide a force, a prescribed position or a connection that constrains relative motion. A second author supplying a force on the same body contributes to its balance. One prescribing the same position must agree with the existing constraint. Specify what absorbs the reaction force for an externally driven boundary.

The [spindle bridge record](../behavior/stage-b/cards/07.md) illustrates what is left out by a single coordinate. A crosslink concerns a pair of adjacent structures. Its consequences can depend on which pair, how long they were connected and what happens when one is lost. A bridge count alone cannot identify which filament is protected. This is an open design requirement. The record supplies no numerical force law and the controlled comparison remains unreleased.

## What Python forced here

- **An equation is `balance(left, right)`.** Python's `==` has to return a truth value, or dictionaries and tests stop working. It cannot also build an equation. [D22](../../python-framework/DECISIONS.md#decisions)
- **Velocity is a variable.** No line says when to compute it. The balance determines it while `moving` holds. [D28](../../python-framework/DECISIONS.md#decisions)
- **The units had to be declared.** `unit("L")` and `unit("force")`. That drive minus load minus drag times velocity is a force is checked on import.
- **The input became a parameter.** The run overrides `load`. An input supplied over time would be a signal.
- **Motion is a law with a stopping condition.** `law(of=position, rate=velocity, until=...)`. The arrival event names the same threshold.
- **Not computed.** Arrival at 2 T and 4 T, and what a process at 3 T can do. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** The frame of a measurement, contact with a moving receiver, reaction forces, work as force times distance, and a crosslink between a named pair. [G27](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Charge and voltage](13-physics.md) · [Contents](README.md) · [Observation and initialization →](15-observations.md)
