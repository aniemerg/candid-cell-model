# Can this filament still grow?

*Third edition. [Second edition of this page](../second-edition/01-filament.md). The Python comes from [`examples/ch01_filament`](../../python-framework/examples/ch01_filament/).*

[Contents](README.md) · [Authoring reference](authoring.md) · [Writing the same behavior two ways](time.md) · [Evidence and decisions](../second-edition/evidence.md) · [First edition](../first-edition/README.md)

You are adding actin exchange to a model of the membrane skeleton. A colleague has already described how spectrin and adducin associate with a filament. You ask for the state of two cells after one unit of time.

| Your colleague reports | Cell 1 | Cell 2 |
| --- | --- | --- |
| Actin in this filament | 5 units | 5 units |
| Actin in the local pool | 3 units | 3 units |
| Spectrin associated with the filament | Yes | Yes |
| Adducin bound to the assembly | Yes | Yes |
| **May I add actin at this end?** | **Yes** | **No** |

What did your colleague leave out?

The [record for alpha–beta adducin](../behavior/stage-b/cards/01.md) describes binding to the spectrin–actin assembly. It also describes capping the fast-growing end of the filament, preventing both addition and loss. It leaves the time between binding and capping open. Our example uses the stated plasma membrane and tissue context. The record is an inferred reconstruction. **The timing, amounts and rates below are invented for teaching.**

Suppose it takes one unit of uninterrupted binding to cap the end. In cell 1 adducin has just bound. In cell 2 it bound at the start. You need to know whether the end is capped. Your colleague needs to remember when the binding began.

## Write the two contributions

The following is the proposed author interface in Python. Each class describes what one person could contribute independently. We use teaching time `T` and a divisible amount of actin `U`. An annotated name is something the run must supply. The skeleton author asks for an end that follows its position, so the named end E stays with filament F as its terminal subunit changes.

```python
class Skeleton(Component):
    source = (
        "Record CPX-2638 for alpha-beta adducin supports binding to the spectrin-actin assembly "
        "and capping of the fast-growing end. Both waiting times are invented for teaching."
    )

    filament: Subject = role("actin filament")
    end: Subject = role("fast-growing end", of=filament, follows=Follows.POSITION)
    spectrin: Subject = role("spectrin")
    adducin: Subject = role("adducin assembly")

    partner = choice(on=spectrin, one_of=(nothing, filament))
    bound = flag(on=adducin)  # adducin is available exactly when unbound
    capped = published(flag(on=end))  # readable at every instant, including the one it changes

    associate = event(
        after=held(partner.is_(nothing), 1 * T),  # nearby and separate for 1 T
        sets=[partner.to(filament)],
    )
    bind_adducin = event(
        when=partner.is_(filament) & ~bound,  # at once, including at the start
        sets=[bound.to(True)],
    )
    cap = event(
        after=held(bound & partner.is_(filament), 1 * T, follows=bound),  # this binding, unbroken
        sets=[capped.to(True)],
    )

    departures = open_question(
        "If adducin or spectrin departs, what happens to a completed cap?", about=[capped]
    )
```

Each event happens at most once here. Binding starts immediately when possible, including at initialization. No departures occur during these three time units. A future author introducing departures must say what happens to a completed cap. A wait written with `held` returns to zero when its condition breaks, unless the author states another policy. That rule concerns a wait still in progress.

`published(...)` marks the one fact other authors may rely on. `partner` and `bound` stay private to the skeleton.

```python
class Exchange(Component):
    source = "Second edition, chapter 1 and the authoring reference. Both rates are invented."

    capped: PublishedFlag = reads_flag()  # may material be added or lost at this end?
    filament: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)

    addition = parameter(2 * U / T, nonnegative=True)
    loss = parameter(1 * U / T, nonnegative=True)

    permitted = ~capped & (filament > 0) & (supply > 0)

    add = flow(source=supply, target=filament, rate=when(permitted, addition), publish_total=True)
    remove = flow(source=filament, target=supply, rate=when(permitted, loss), publish_total=True)

    sharing = open_question(
        "If another process claims the same stock, which policy shares it?",
        about=[filament, supply],
    )
```

Each transfer debits its source and credits its destination once. The exchange author can replace either constant with a function of declared inputs. The skeleton author can change the binding law without editing either transfer.

## Change one starting fact

Start both cells with four units in each location, an uncapped end and available adducin. In cell 1 spectrin starts nearby and separate. In cell 2 start the same spectrin already associated with F. Everything else stays fixed.

The run file names the things in this patch of membrane and wires each component to them.

```python
patch = Cell("patch", source="One filament, one end and one local region. All amounts are invented.")
F = patch.subject("F", "actin filament")
E = patch.subject("E", "fast-growing end", of=F, follows=Follows.POSITION)
L = patch.subject("L", "local region")
S = patch.subject("S", "spectrin")
A = patch.subject("A", "adducin assembly")
actin_in_F = patch.stock(F, "actin", U)
actin_in_L = patch.stock(L, "actin", U)

skeleton = Skeleton(filament=F, end=E, spectrin=S, adducin=A)
exchange = Exchange(capped=skeleton.capped, filament=actin_in_F, supply=actin_in_L)

model = compose(patch, skeleton, exchange)
```

It then supplies a start, asks its questions and changes one fact.

```python
cell_1 = run(
    model,
    label="cell 1, spectrin starts separate",
    until=3 * T,
    start={
        actin_in_F: 4 * U,
        actin_in_L: 4 * U,
        skeleton.partner: nothing,  # spectrin nearby and separate
        skeleton.bound: False,  # adducin available
        skeleton.capped: False,
    },
    waits_start_at_zero=True,
    observe=[
        at(1 * T, actin_in_F, actin_in_L, skeleton.capped),
        at(3 * T, actin_in_F, actin_in_L, skeleton.capped),
        history(exchange.add.total, exchange.remove.total),
    ],
    expectations=expected.CELL_1,
)

# Change one starting fact. Everything else is shared with the first run.
cell_2 = cell_1.changing(
    {skeleton.partner: F},
    label="cell 2, spectrin starts associated",
    expectations=expected.CELL_2,
)
```

In cell 1 association takes until 1 T. Binding follows at that same instant. The cap matures at 2 T. In cell 2 binding starts at 0, so the cap matures at 1 T. Exchange earns its full work up to the instant of capping. A report at that instant sees the newly capped end.

| Start | Read at | Capped | Added | Removed | Filament | Local pool |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Separate | 1 | No | 2 | 1 | 5 | 3 |
| Associated | 1 | Yes | 2 | 1 | 5 | 3 |
| Separate | 3 | Yes | 4 | 2 | 6 | 2 |
| Associated | 3 | Yes | 2 | 1 | 5 | 3 |

These numbers were worked out on paper. Each run carries its rows as expectations for a future engine. `cell_1.execute()` fails explicitly until one exists.

At time 1 the inventories match and the next rates differ. At time 3 the caps match and the accumulated transfers differ. A report at 1½ would reveal the difference in growth without changing either history.

**Try changing the question.** Would an unchanged filament size prove that the end was capped? Set both free-end rates to 1 U/T. The filament size now stays at four even while material enters and leaves. An author following turnover needs both transfers. An author asking only about size can use their difference.

In the run file the edit is one override. Every declaration still checks. Only execution would show the unchanged size.

```python
equal_rates = cell_1.with_parameters(
    {exchange.addition: 1 * U / T, exchange.loss: 1 * U / T},
    label="cell 1 with both rates 1 U/T",
    expectations=expected.EQUAL_RATES,
)
```

## What the simulator must do

- Resolve both uses of E to the same end. A new terminal subunit must not silently restart the binding wait.
- Carry the unfinished wait across reads and restarts. If a saved cell has bound adducin but no binding age, ask for the missing history or preserve the possible completion times.
- Let association enable binding immediately. Integrate exchange up to capping and change the rates there, even when no report is requested.
- Keep the cap available to other authors without making them reconstruct the binding mechanism.

The central design question for this edition is **what must my contribution make available for the next process to behave correctly?** Often the answer is a small public fact, such as the cap on E. Computing and maintaining that fact may require much richer internal state.

## What Python forced here

- **Who owns an amount.** The edition gives two readings. Here the patch declares each amount as a shared balance and exchange contributes transfers to it. [D1](../../python-framework/DECISIONS.md#decisions)
- **Asking which alternative holds.** `partner.is_(filament)` builds a condition. `==` is left to compare declarations. [D3](../../python-framework/DECISIONS.md#decisions)
- **No Python `if` on the cell.** `if capped:` would be decided while the file is imported, before any cell exists. The type checker reports it. Conditions combine with `&`, `|` and `~`, and `when(condition, rate)` switches a rate. [D4](../../python-framework/DECISIONS.md#decisions)
- **The run owns the start.** A wait that is already counting at the start needs its age, or the run's statement that waits start at zero. [D10](../../python-framework/DECISIONS.md#decisions)
- **`observe` moved to the run.** The component publishes the records `add.total` and `remove.total`. The run asks for them. [I6](../../python-framework/DECISIONS.md#inconsistencies-found-in-the-second-edition)

<!-- guide navigation -->

---

[Contents](README.md) · [Molecular forms and evidence →](02-forms.md)
