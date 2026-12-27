# Where does a new function belong?

*Third edition. [Second edition of this page](../second-edition/07-functions.md). The Python comes from [`examples/ch07_functions`](../../python-framework/examples/ch07_functions/).*

A colleague has already supplied a flow for making RNA and another for removing it. You want to add repression. Can you change a parameter, or do you need a new process?

The first question is *which result does the regulator change?* An [overnight expression record](../first-edition/07-regulation.md) connects GLI3R with repression of GLI1 expression under a stated signaling condition. It motivates a regulatory relationship. It leaves the affected product, subcellular route and numerical response to the model author.

## Define what the caller will receive

For this hypothetical RNA model, R is a divisible amount in amol. Supply a synthesis rate, a loss coefficient and a dimensionless factor. Precursors and breakdown products cross the modeled boundary.

```python
class Turnover(Component):
    source = "A hypothetical RNA model. Every number is a teaching choice."

    rna: Stock = reads_amount(amol)

    synthesis = parameter(2 * amol / s)
    loss = parameter(0.25 / s)

    make = flow(source=external("precursors"), target=rna, rate=synthesis)
    remove = flow(source=rna, target=external("products"), rate=loss * rna)
```

The response is an ordinary Python function with typed arguments. `units_of` names the argument whose unit the result carries.

```python
@function(units_of="baseline")
def adjust(baseline: Quantity, switch: bool, scale: Quantity) -> Quantity:
    """Accepts a nonnegative rate, a truth value and a dimensionless factor."""
    if baseline.value < 0:
        raise ValueError("The baseline rate cannot be negative.")
    return baseline * scale if switch else baseline
```

Repression is a separate component. It receives the colleague's flow through a port and replaces that flow's effective rate.

```python
class Repression(Component):
    source = (
        "An overnight expression record connects GLI3R with repression of GLI1 expression. "
        "The affected result and the numerical response are the model author's choices."
    )

    target: Flow = reads_flow(amol / s)

    scale = parameter(0.25, within=(0, 1))
    switch = signal(False, then=[(1 * s, True)])  # off until 1 s, on from 1 s

    repression = control(target=target, replace=adjust.of(target.baseline, switch, scale))
```

Make the control a read of the baseline at each evaluation. Repeatedly editing the stored parameter would quarter it again whenever the framework reevaluated the rate. `target.baseline` is that read. The control never writes the colleague's parameter.

## Try changing only the target

Use the first edition’s deliberately sampled clock. Start at 4 amol. Hold both rates for one second from each sample. During the first second, production adds 2 and loss removes 1. At the next sample R is 5 and the unscaled removal rate is 1.25.

| Choice from 1 to 2 s | Made | Removed | Final R |
| --- | ---: | ---: | ---: |
| No control | 2 | 1.25 | 5.75 |
| Scale production | 0.5 | 1.25 | 4.25 |
| Scale removal | 2 | 0.3125 | 6.6875 |

The run wires the same control to one flow or to the other.

```python
cell = Cell("cell", source="One cell holding a divisible amount of one RNA.")
here = cell.subject("cytoplasm", "compartment")
R = cell.stock(here, "RNA", amol)

turnover = Turnover(rna=R)

on_production = Repression(target=turnover.make)
on_removal = Repression(target=turnover.remove)

no_control = run(compose(cell, turnover), label="no control", until=2 * s, start={R: 4 * amol})

# The same start, with the control wired to one flow or to the other.
scale_production = no_control.with_model(
    compose(cell, turnover, on_production), label="scale production"
)
scale_removal = no_control.with_model(compose(cell, turnover, on_removal), label="scale removal")
```

No engine advances the clock, so the package does not produce the table's final amounts. It does evaluate each declared rate in a supplied state. These are the rates the table holds for one second.

```text
supplied state                           make        remove
no control, R = 4 amol                   2 amol/s    1 amol/s
no control, R = 5 amol                   2 amol/s    1.25 amol/s
scale production, switch on, R = 5 amol  0.5 amol/s  1.25 amol/s
scale removal, switch on, R = 5 amol     2 amol/s    0.3125 amol/s
```

A reviewer seeing only “reduces activity by 75%” cannot even determine which way R will go relative to the uncontrolled result. [The OS9 correction](../parallel/rounds/R03/R03-D-078-Q13438/review-02.md) adds a second warning. A process could occur less often with unchanged extent per occurrence. Name whether the target is a frequency, speed, probability, duration, capacity or final amount.

## Reuse, replace or add state

| Desired change | What the author supplies | Failure worth detecting |
| --- | --- | --- |
| Set different rates by form | A table keyed by exact form with output units | A missing key silently takes another form’s value |
| Fit a curve to a signal | Input range, interpolation, extrapolation policy and result | A concentration is passed to a function expecting count |
| Change an entire response | Another function satisfying the same input and result requirements | A function spends material during evaluation |
| Require an additional partner | A new binding, validity condition and behavior when the partner is absent | Absence of evidence becomes a zero amount |
| Remember a past signal | Persistent state with an initial value and rules for setting and clearing it | A parameter is mutated during a read |

For example, switch repression on at a reading of at least 8 and off at 3 or less. Start off. The sequences 2, 9, 5 and 2, 6, 5 both end at 5. Only the first produces the lower rate. The model needs one remembered bit plus the sensing schedule. It need not save every past value unless a reader also needs that history.

## Combine and calibrate explicitly

With a baseline of 2, stimulation by three and a ceiling of 4, scaling then limiting gives 4. Limiting then scaling gives 6. An author who owns the effective rate must publish the order or a common equation. Two unrelated declarations that both replace the final value are an unresolved conflict.

```python
def stimulate(rate: Quantity, by: int) -> Quantity:
    return rate * by


def limit(rate: Quantity, ceiling: Quantity) -> Quantity:
    return min(rate, ceiling)


def scale_then_limit(baseline: Quantity, by: int, ceiling: Quantity) -> Quantity:
    return limit(stimulate(baseline, by), ceiling)


def limit_then_scale(baseline: Quantity, by: int, ceiling: Quantity) -> Quantity:
    return stimulate(limit(baseline, ceiling), by)
```

The two compositions return 4 and 6 amol/s. Wire a second, unrelated control to the same flow and the check reports the conflict.

```python
# Two unrelated controls that both replace the same rate.
second = Repression(target=turnover.make).named("second_repression")
two_controls = no_control.with_model(
    compose(cell, turnover, on_production, second), label="two controls on production"
)
```

```text
open          unsettled-control
question      Which replacement of the rate of turnover.make applies?
because       repression.repression and second_repression.repression each replace its effective rate.
needed        An order in which they apply, or one common function.
```

Keep calibrated parameters together. If a source gives admissible pairs (capacity 4, threshold 2) and (capacity 8, threshold 4), both give a ratio of two in matching units. Combining the largest capacity with the smallest threshold invents a ratio of four. For a comparison, say which parameters are held across the edit and which are estimated again. If a table contains alternatives without probabilities, preserve the alternatives.

## What Python forced here

- **A function is called on real values.** `adjust(2 amol/s, True, 0.25)` runs in a test and returns 0.5 amol/s. Inside a rate, `adjust.of(...)` applies the same function to declared facts, and the framework records what it reads. [D24](../../python-framework/DECISIONS.md#decisions)
- **The control is a component and its target is a port.** The notation wrote `target make.rate` inside the control. In Python the run wires the target, so changing only the target is changing one argument. [D25](../../python-framework/DECISIONS.md#decisions)
- **The valid range is checked twice.** `parameter(0.25, within=(0, 1))` is checked where it is declared, and again when a run overrides the value.
- **Precursors and products are named as external.** A flow needs two ends. `external("precursors")` says that material crosses the modeled boundary and that no stock of it is kept.
- **Not computed.** The final amounts in the table need time to advance. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** A table of rates keyed by exact form, a fitted curve with its extrapolation policy, a remembered signal and calibrated parameters kept together. None has a notation block. [G23](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Chemistry and change](06-changes.md) · [Contents](README.md) · [Jobs and their products →](08-products.md)
