# One pump, two ions and an electrical reader

*Third edition. [Second edition of this page](../second-edition/13-physics.md). The Python comes from [`examples/ch13_physics`](../../python-framework/examples/ch13_physics/).*

A transport author publishes sodium export. A chemistry author publishes ATP consumption. An electrical author supplies an outward current. What stops the simulator from counting three independent jobs?

Give them one common extent of work. The [original pump exercise](../first-edition/01-pump.md) supplies the following cycle and a separate sodium return. The rates, stocks, membrane properties and clock are illustrative. This example tracks the named species and charge crossings only.

## Write the cycle once

```python
class Pump(Component):
    source = "The first edition's pump exercise. Rates, stocks and the clock are illustrative."

    na_inside: Stock = reads_amount(amol)
    na_outside: Stock = reads_amount(amol)
    k_inside: Stock = reads_amount(amol)
    k_outside: Stock = reads_amount(amol)
    atp: Stock = reads_amount(amol)
    water: Stock = reads_amount(amol)
    adp: Stock = reads_amount(amol)
    phosphate: Stock = reads_amount(amol)
    proton: Stock = reads_amount(amol)

    capacity = parameter(6 * amol / s, nonnegative=True)  # forward cycles at saturating ATP
    half = parameter(4 * amol)

    pump = cycle(
        rate=capacity * atp / (half + atp),
        per_cycle=[
            move(3, na_inside, na_outside),
            move(2, k_outside, k_inside),
            spend(1, atp),
            spend(1, water),
            form(1, adp),
            form(1, phosphate),
            form(1, proton),  # formed inside. It does not cross the membrane.
        ],
        publish_extent=True,  # X, in amol of forward cycles
    )
```

```python
class Return(Component):
    source = "A separate sodium return, supplied with the exercise."

    na_inside: Stock = reads_amount(amol)
    na_outside: Stock = reads_amount(amol)

    back = cycle(
        rate=2 * amol / s,
        per_cycle=[move(1, na_outside, na_inside)],
        publish_extent=True,  # Y, in amol of sodium
    )
```

The run declares the surface, its two sides and the charge of each species.

```python
cell = Cell("cell", source="Illustrative stocks. Only the named species and charge crossings.")
inside = cell.subject("inside", "side of the surface")
outside = cell.subject("outside", "side of the surface")
surface = cell.boundary("surface", inside=inside, outside=outside)  # positive direction outward

na_in = cell.stock(inside, "Na", amol, charge=+1)
na_out = cell.stock(outside, "Na", amol, charge=+1)
k_in = cell.stock(inside, "K", amol, charge=+1)
k_out = cell.stock(outside, "K", amol, charge=+1)
atp = cell.stock(inside, "ATP", amol)
water = cell.stock(inside, "water", amol)
adp = cell.stock(inside, "ADP", amol)
phosphate = cell.stock(inside, "phosphate", amol)
proton = cell.stock(inside, "proton", amol, charge=+1)
```

```python
# The electrical reader. Net positive charge carried outward, for each unit of each extent.
net_outward_charge = model.crossing_charge(surface)
```

```text
net positive charge outward  for each unit of
+1                           pump.pump
-1                           return.back
```

The proton is formed inside. Its appearance does not put it across the membrane. The electrical reader uses the signed crossings. It cannot spend the ions again. Nobody writes X − Y. `crossing_charge` derives it from the declared moves and the declared charges: three sodium out and two potassium in for each pump cycle, one sodium in for each unit of return.

Let maximum pump capacity be 6 amol of cycles per second. Multiply by ATP amount divided by (4 amol + ATP amount). Hold that rate from each integer second to the next. Return sodium at 2 amol/s. Initially sodium is 30 inside and 70 outside, potassium 60 inside and 40 outside, ATP 8, ADP 0 and water 100, all in amol. The other named products start at zero.

| Interval | X | Y | ATP left | Na⁺ inside | K⁺ inside | Net charge amount out |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0–1 s | 4 | 2 | 4 | 20 | 68 | 2 |
| 1–2 s | 3 | 2 | 1 | 13 | 74 | 1 |

The package evaluates the declared rate in a supplied state, and lists what one accepted extent changes. It does not advance the clock, so the table above is the edition's arithmetic.

```text
supplied state             pump      return
ATP 8 amol                 4 amol/s  2 amol/s
ATP 4 amol                 3 amol/s  2 amol/s
ATP 8 amol, capacity zero  0 amol/s  2 amol/s
```

```text
4 amol of accepted pump cycles  changes
inside.Na                       -12 amol
outside.Na                      +12 amol
outside.K                       -8 amol
inside.K                        +8 amol
inside.ATP                      -4 amol
inside.water                    -4 amol
inside.ADP                      +4 amol
inside.phosphate                +4 amol
inside.proton                   +4 amol
```

The first rate is 6 × 8/12. At 1 s another component sees only four units of ATP left, so the rate becomes 6 × 4/8. Over the two intervals ADP, phosphate and the proton product each gain seven, and water falls to 93. Setting the active pump capacity to zero keeps ATP at eight and leaves 32 sodium inside at 1 s. Missing capacity would instead leave that calculation open.

## Who determines voltage?

Take voltage as inside relative to outside. One amol of elementary charges carries about 96.485 fC. Over the first second the net outward charge is 192.97 fC. On a fixed 20 pF membrane with no other currents, the voltage change is −192.97 fC / 20 pF, or about −9.65 mV. Starting at −50 mV gives about −59.65 mV.

An author can instead impose −50 mV throughout. The electrical account then owes an inward compensating charge of 192.97 fC. Its carrier is unknown until specified. A prescribed voltage and a free voltage update cannot both own the same value. If a channel responds to the evolving voltage, declare whether it samples at stated times or participates continuously in the coupled problem.

## A total can hide a transient

The [KCND3 pair](../parallel/rounds/R03/R03-B-090-Q9UK17/draft-01.md) and [independent reading](../parallel/rounds/R03/R03-C-090-Q9UK17/draft-01.md) suggest a smaller question. Suppose 0.020 amol of potassium moves outward over two milliseconds. The charge is 1.9297 fC. What current will the next process see?

| History | First millisecond, mean pA | Second millisecond, mean pA |
| --- | ---: | ---: |
| Everything in the first half | 1.9297 | 0 |
| Half in each | 0.96485 | 0.96485 |

The two-millisecond mean agrees. A rule that responds to a first-window mean above 1 pA acts in just one history. No additional precision in the total can distinguish them. A contributor supplying an interval amount should declare whether a finer profile is available.

## Check dimensions at the connection

A current density requires area before it becomes current. A concentration rate requires volume and its change before it gives an amount rate. If concentration is c and volume V, the amount rate is V dc/dt + c dV/dt. A rate per unit of dry mass per hour needs mass and the hour-to-second conversion. Reject a connection that lacks its required geometry or scale. A guess of one can silently change an entire cell’s budget.

## What Python forced here

- **Charge belongs to the species.** `cell.stock(inside, "Na", amol, charge=+1)`. The notation's `derive` line is not written by anyone. It follows from the moves. [D27](../../python-framework/DECISIONS.md#decisions)
- **A move has two ends. `spend` and `form` have one.** The proton has a charge and no move, so it adds nothing to the crossing.
- **The rate is arithmetic on amounts.** `capacity * atp / (half + atp)` is checked on import to be in amol/s. Adding `half` in another unit is an error.
- **An extent is applied once.** `model.effects(pump.pump, 4 * amol)` lists every linked change of four accepted cycles. Transport, chemistry and charge read the same extent.
- **Not computed.** The interval table, the capacity-zero comparison at 1 s and everything under voltage. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** Who owns voltage, capacitance, a current's time basis, an interval total against a finer profile, and connections that need area or volume. None has a notation block. [G26](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Changing structures](12-structure.md) · [Contents](README.md) · [Frames and forces →](14-motion.md)
