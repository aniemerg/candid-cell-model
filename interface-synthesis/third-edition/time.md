# Writing the same behavior two ways

*Third edition. [Second edition of this page](../second-edition/time.md). The Python comes from [`examples/ch18_time`](../../python-framework/examples/ch18_time/).*

[Filament example](01-filament.md) · [Authoring reference](authoring.md) · [Evidence](../second-edition/evidence.md)

The author of a calcium pump wants to say how quickly it moves calcium. The author of a return path wants to supply an equation. Can they describe one patch of membrane without agreeing on which function runs first?

[The supplied record](../behavior/stage-b/cards/04.md) describes inhibition of SERCA by unphosphorylated phospholamban in the membrane of the cardiac sarcoplasmic reticulum. It gives no rate for either form and leaves the effect of phosphorylation unresolved. Everything quantitative below is a teaching choice, as is the return path.

## Start with two transfers

Start with 8 units of calcium in the cytoplasm C and 2 in the reticulum S. Keep the selected protein form fixed. Change only its initial value in the second history. Use teaching units U and T.

| Author | Contribution | Each unit of accepted work |
| --- | --- | --- |
| Pump | While C is positive, request 1 U/T with unphosphorylated PLN or 2 U/T with phosphorylated PLN. | Remove one U from C and add one to S. |
| Return path | Request half the current S per T. | Remove one U from S and add one to C. |

Each row of the table is one component.

```python
@function(units_of="slow")
def pump_request(
    cytoplasm: Quantity, phosphorylated: bool, slow: Quantity, fast: Quantity
) -> Quantity:
    """While C is positive, request by the form of PLN. Request nothing from an empty source."""
    if cytoplasm.value <= 0:
        return slow * 0
    return fast if phosphorylated else slow


class Pump(Component):
    source = "The record gives no rate for either form. Both rates are teaching choices."

    cytoplasm: Stock = reads_amount(U)  # C
    reticulum: Stock = reads_amount(U)  # S
    phosphorylated: PublishedFlag = reads_flag()  # the selected form of PLN, fixed for a run

    unphosphorylated_rate = parameter(1 * U / T)
    phosphorylated_rate = parameter(2 * U / T)

    pump = flow(
        source=cytoplasm,
        target=reticulum,
        rate=pump_request.of(cytoplasm, phosphorylated, unphosphorylated_rate, phosphorylated_rate),
        publish_total=True,  # P, the cumulative amount pumped
    )


class ReturnPath(Component):
    source = "The return path is a teaching choice."

    cytoplasm: Stock = reads_amount(U)
    reticulum: Stock = reads_amount(U)

    fraction = parameter(0.5 / T)

    back = flow(
        source=reticulum,
        target=cytoplasm,
        rate=fraction * reticulum,  # half the current S per T
        publish_total=True,  # R, the cumulative amount returned
    )
```

Suppose both requests are granted while both stocks are positive. The pump changes the input to the return path as it works. A framework that reads S once at the beginning of the interval and holds the return rate at 1 U/T will get a different answer in the edited history.

## Or contribute relationships to one problem

Let P and R be cumulative amounts pumped and returned since the start, initially zero. In numerical teaching units, let v be the selected pump rate. While both sides remain positive, publish

```python
class PumpLaw(Component):
    source = "The pump author's relation. The rate is a teaching choice."

    pumped: Variable = reads_variable(U)  # P

    v = parameter(1 * U / T)  # the selected pump rate

    pumping = law(of=pumped, rate=v)  # dP/dt = v


class ReturnLaw(Component):
    source = "The return author's relation."

    returned: Variable = reads_variable(U)  # R
    reticulum: Variable = reads_variable(U)  # S

    fraction = parameter(0.5 / T)

    returning = law(of=returned, rate=fraction * reticulum)  # dR/dt = S/2


class Balances(Component):
    source = "The shared balances. Each holding is defined by its signed transfers."

    cytoplasm: Variable = reads_variable(U)  # C
    reticulum: Variable = reads_variable(U)  # S
    pumped: Variable = reads_variable(U)
    returned: Variable = reads_variable(U)

    cytoplasm_balance = balance(cytoplasm, 8 * U - pumped + returned)  # C = 8 − P + R
    reticulum_balance = balance(reticulum, 2 * U + pumped - returned)  # S = 2 + P − R
```

The transfer description can carry C and S as state and accumulate P and R for reports. The equation description can carry P and R as state and recover C and S from the balances. Both give the return author the **current** S.

One run file holds both descriptions.

```python
# ----- as two transfers. C and S are state. P and R accumulate for reports.

patch = Cell("patch", source="One patch of membrane. Every amount is a teaching choice.")
cytoplasm = patch.subject("C", "cytoplasm")
reticulum = patch.subject("S", "sarcoplasmic reticulum")
pln = patch.subject("PLN", "phospholamban")
C = patch.stock(cytoplasm, "calcium", U)
S = patch.stock(reticulum, "calcium", U)
phosphorylated = patch.flag(pln, "phosphorylated")

pump = Pump(cytoplasm=C, reticulum=S, phosphorylated=phosphorylated)
back = ReturnPath(cytoplasm=C, reticulum=S).named("return")

unphosphorylated = run(
    compose(patch, pump, back),
    label="transfers, unphosphorylated PLN",
    until=3 * T,
    start={C: 8 * U, S: 2 * U, phosphorylated: False},
)
edited = unphosphorylated.changing({phosphorylated: True}, label="transfers, phosphorylated PLN")

# ----- as relationships. P and R are state. C and S are recovered from the balances.

problem = Cell("problem", source="The same patch. Four unknowns shared by three contributors.")
P = problem.variable("P", U, start=0)
R = problem.variable("R", U, start=0)
C_ = problem.variable("C", U)
S_ = problem.variable("S", U)

pump_law = PumpLaw(pumped=P)
return_law = ReturnLaw(returned=R, reticulum=S_)
balances = Balances(cytoplasm=C_, reticulum=S_, pumped=P, returned=R)

rate_one = run(
    compose(problem, pump_law, return_law, balances),
    label="relations, v = 1",
    until=3 * T,
)
rate_two = rate_one.with_parameters({pump_law.v: 2 * U / T}, label="relations, v = 2")
```

The package evaluates the opening rates of each. The two descriptions give the same opening rates in both histories.

```text
description  history               pump   return
transfers    unphosphorylated PLN  1 U/T  1 U/T
transfers    phosphorylated PLN    2 U/T  1 U/T
relations    v = 1                 1 U/T  1 U/T
relations    v = 2                 2 U/T  1 U/T
```

Subtract the return rate from the pump rate. The receiving amount obeys dS/dt = v − S/2, starting at 2. With v = 1 it stays at 2. With v = 2 it rises toward 4 according to S = 4 − 2 exp(−t/2). Then P = vt, R = 2 + P − S, and C = 10 − S.

| Pump rate | Time | Pumped P | Returned R | Cytoplasm C | Reticulum S |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 | 8 | 2 |
| 1 | 3 | 3 | 3 | 8 | 2 |
| 2 | 1 | 2 | 1.213 | 7.213 | 2.787 |
| 2 | 3 | 6 | 4.446 | 6.446 | 3.554 |

### A wrong answer that conserves calcium

One [submitted table](../behavior/stage-b/work/B/open/04/draft-01.md) ended the last row with 5.554 and 4.446. The two numbers sum to 10. The [reviewer](../behavior/stage-b/work/B/open/04/review-01.md) caught the problem by checking the path totals. The pump moved 6 units and 4.446 returned. The receiving side gained 1.554, so its two initial units must have become **3.554**.

The package makes that check. Supply the reported transfers P and R, and it recovers each holding from its balance. A reported holding that differs is caught, even when the two holdings still sum to ten.

```text
reported row                 C from its balance  S from its balance  reported C  reported S  agrees
v = 1, time 1                8 U                 2 U                 8 U         2 U         yes
v = 1, time 3                8 U                 2 U                 8 U         2 U         yes
v = 2, time 1                7.213 U             2.787 U             7.213 U     2.787 U     yes
v = 2, time 3                6.446 U             3.554 U             6.446 U     3.554 U     yes
v = 2, time 3, as submitted  6.446 U             3.554 U             5.554 U     4.446 U     no
```

A framework should let a reader ask *which transfers account for this change?* Check each holding against its signed transfers. If a holding is derived from those transfers, use that same definition for the report. An independently editable copy can drift. The corrected arithmetic here is an editorial demonstration. The returned draft retains its original decision.

### When are the two descriptions interchangeable?

The two independent authors chose matching laws over the range reached here. Their empty-source rules differ. [A](../behavior/stage-b/work/A/open/04/draft-01.md) allows simultaneous return to fund some pumping at C = 0. [B](../behavior/stage-b/work/B/open/04/draft-01.md) sets the pump rate to zero there. With ten units initially on the receiving side, a return rate of five and a pump request of two, the opening rates would differ. That check concerns the instant of contact. It gives no guarantee of a unique continuation at a discontinuity.

Before replacing one contribution with the other, say whether that boundary can occur, which rule applies there and what an observing process can see. This example supports equivalence for the two histories in the table. It leaves the wider replacement question open.

## How the clock connects to the filament example

The [filament](01-filament.md) also admits an equation description. Let h be time spent with the end free since the start, in teaching units. Its derivative is one while free and zero while capped. The filament amount is 4 + h. Cumulative addition and removal are 2h and h. Those equations still need the rule that determines when the cap closes.

A contribution that changes continuously and one that acts at an instant can therefore meet on the same timeline. For this draft, use the following interpretation when the author asks for immediate response.

1. Advance continuous quantities together to the earliest relevant change, including a threshold reached between reports. Credit work up to it once.
2. Apply external changes due there. Check competing actions against a common state. Use a supplied joint rule for incompatible claims. If none was given, preserve admissible alternatives and identify what prevents a unique choice.
3. Commit compatible effects together. Check again at the same instant for newly enabled actions. Retire each spent opportunity. Flag an endless chain of immediate actions as unsettled.
4. Report the settled result, unless the reader explicitly requests the earlier side. Keep pending waits and prior choices across a restart.

An explicitly sampled controller may hold a rate until its next scheduled sample. A passive report never schedules that sample. A numerical method may approximate a declared law, but a change of solver step must not silently introduce a new biological delay.

This is one proposed interpretation. The joint equations, histories of individual occurrences and explicitly sampled rules remain available for comparison. The paused controlled trials have supplied no results.

## What Python forced here

- **“1 U/T or 2 U/T by form” is a function.** `pump_request` takes the amount, the form and the two rates. It is called on real values in a test and applied to declared facts in the flow. [D24](../../python-framework/DECISIONS.md#decisions)
- **Shared unknowns belong to the problem.** `problem.variable("P", U, start=0)` declares each once. Three components receive them through ports. No component owns C or S.
- **State and recovered values are told apart by what is declared.** P and R have a law and a start. C and S have neither, so the balances determine them. [D28](../../python-framework/DECISIONS.md#decisions)
- **The holdings have one definition.** In the relations form C and S exist only through their balances. An independently editable copy cannot drift, because there is no copy.
- **Not computed.** The table of P, R, C and S over time. The package checks its rows against the balances. It does not produce them. [G21](../../python-framework/DECISIONS.md#what-did-not-translate)
- **Not translated.** “While both sides remain positive”, the differing empty-source rules, and the four-step interpretation of immediate response. [G28](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← A third contributor](17-composition.md) · [Contents](README.md) · [Mathematical foundations →](18-foundations.md)
