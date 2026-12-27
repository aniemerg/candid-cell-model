# What can I contribute?

*Third edition. [Second edition of this page](../second-edition/authoring.md). The Python comes from [`examples/ch20_authoring`](../../python-framework/examples/ch20_authoring/).*

[Start with the filament](01-filament.md) · [Behavior and time](time.md) · [Decision record](../second-edition/evidence.md)

Suppose another author wants your calcium channel. They might need to know that a particular protein form has a recorded activity, that an assembled channel is present in this membrane, that its pore is open, or that an ion has crossed it. Those questions call for four different contributions. Declaring the first should never cause the simulator to invent the fourth.

## Give the reader a name they can use

Start with the [first edition’s declarations](../first-edition/17-reference.md). Add the following information wherever another contribution depends on it. A library can supply common declarations once for an entire family.

| Write | What you mean | What the framework checks |
| --- | --- | --- |
| `bind` | The specific subject, place, property and unit I mean. Say whether I follow an individual, a position, a current occupant or an earlier observation. | Both authors mean the same thing. If a part moves, is replaced or disappears, apply the declared correspondence or leave the reference unresolved. |
| `state` and `initial` | A fact carried through time, its owner, starting value and any prior history that matters. | A supplied starting fact consumes no material and generates no new occurrence. A missing age stays unknown. |
| `parameter`, `signal`, `function` | A setting fixed for a run, a supplied history, or a relationship with named arguments, domains and result units. | Evaluate with the declared inputs. Repeating a read cannot spend a resource, create a choice or advance a wait. |
| `derive` and `constraint` | A value computed from other facts, or a relation that admissible states must satisfy together. | Check consistency and solve the declared relationships when needed. Several possible solutions need a choice or a set of answers. |
| `flow` and `event` | Work that accrues or a change that happens in one occurrence. Give eligibility, timing and all linked effects. | Honor common limits, agree who can commit the change and apply its effects together once. |
| `publish` | A fact another component may rely on, its validity and the changes that can affect its use. | A dependent rule can detect a relevant change even between reports. |
| `observe` | A question about a history, a distribution or a set of possibilities. Include units, coverage, time and the grouping being counted. | A requested result can be reconstructed from what was retained. Report the specific missing distinction otherwise. |

These are roles in a description. A joint equation can supply several roles, and a single role can take several declarations.

| Role | In Python |
| --- | --- |
| `bind` | An annotated port on a component: `role`, `reads_flag`, `reads_amount`, `reads_flow`, `reads_variable`. The run file wires it. |
| `state` and `initial` | `flag`, `choice`, `quantity`, `cell.stock`, `cell.count`, `cell.flag`. The run gives each a value in `start`. |
| `parameter`, `signal`, `function` | `parameter`, `signal`, `@function` |
| `derive` and `constraint` | `derive`, `variable`, `balance`, `law` |
| `flow` and `event` | `flow`, `cycle`, `event` |
| `publish` | `published(...)`, `publish_total=True`, `publish_extent=True`. Everything else is private. |
| `observe` | `at` and `history` in a run. For a supplied record, a typed function that returns an answer. |

### One passage, two readers

Suppose a contributor supplies one completed inward calcium passage through a membrane. Give the passage an identity shared by the chemistry and electrical accounts.

```python
@dataclass(frozen=True)
class Passage:
    """Passage J. One calcium ion from outside to the cytosol. The identity is shared."""

    name: str
    charge: int = +2  # elementary charges carried by one Ca²⁺


@dataclass(frozen=True)
class Calcium:
    """Whole ions on each side."""

    outside: int
    cytosol: int


def after(passage: Passage, before: Calcium) -> Calcium:
    """The effect. Outside loses one and the cytosol gains one, together and once."""
    if before.outside < 1:
        raise ValueError(f"No ion outside for passage {passage.name} to carry.")
    return replace(before, outside=before.outside - 1, cytosol=before.cytosol + 1)


def inward_charge(passage: Passage) -> int:
    """Derived from the passage. Elementary charges carried inward."""
    return passage.charge


def outward_charge(passage: Passage) -> int:
    """A second reader with the opposite sign convention. It moves nothing."""
    return -inward_charge(passage)


J = Passage("J")
```

Adding the last reader reverses a sign convention and leaves both inventories untouched. A current would require a time basis. A law for future passages would require more again. The [channel example](../parallel/rounds/R03/R03-C-166-Q13936/draft-01.md) stipulates a crossing. The [separate pore example](../parallel/rounds/R03/R03-C-173-CPX-8864/draft-01.md) keeps a pore open and sets the driving force to zero. Its passive law gives zero net transport. That result alone cannot tell a reader whether the pore was closed.

## Tell the simulator when a condition matters

In the [LIN7A scaffold example](../parallel/rounds/R03/R03-D-120-CPX-7744/draft-01.md), a particular interaction between CASK and LIN7A is required for formation. Suppose it is absent at a later observation. Should the simulator dismantle the scaffold?

| If the author means… | The simulator needs to… |
| --- | --- |
| Required when forming | Check the condition on the proposed formation. Meeting it alone supplies no formation law. |
| Required throughout a wait | Track that interval for the named subject. Specify whether interruption cancels, resets or pauses progress. |
| Required to persist | Define the consequence of loss for an existing assembly, including its parts and dependent claims. |

Only the first reading is supported by that example. The other two are options a model author could add with separate justification. A single field called `requires` would let three authors believe they had agreed.

## Specify what is shared

An occurrence has participants and an occasion. A second account of the same attempt is another description. A second molecule may get an attempt of its own. In the [receptor example](../behavior/stage-a/work/C/01/draft-01.md), adding a report leaves the chance of capture by 1 at ¼. Adding a receptor changes it to ⅜. The two receptors share one delivery time.

Apply the same principle to unknowns. If a starting amount is an unknown x and one confirmed transfer adds one unit, publish the later amount as x + 1. The increment is exactly one. Drawing fresh starting amounts for the two observations destroys that conclusion. A common unknown can have no assigned probabilities at all.

A claim on material also needs a time. If an intact part is reserved at 1½ and incorporated at 2½, a further process at 2 cannot take it as free stock or rely on completed assembly. Publish the holder and the state of the job separately. Specify release on cancellation if cancellation is possible.

## Decide how much state to keep

Try two detailed histories your proposed summary would merge. Can every allowed reader obtain the same answer now, after the same next change, and about the past it was promised? One disagreement is enough to narrow the summary’s scope.

- Four known pairs include three documented members of larger complexes. Under complete coverage exactly one is outside. Under partial coverage zero or one is outside. Neither answer establishes use by a channel. [Follow the inventory](../parallel/rounds/R03/R03-A-073-P59768/draft-01.md).
- Two adjacent releases can have exactly the same transfer curve as one long release. A recipient acting once per opening takes two units in the first history and one in the second. Publish the opening identity if it changes eligibility. [Follow the recipient](../behavior/stage-a/work/D/05/draft-01.md).
- With two sites, starting mark counts of (1, 3) and (2, 2) can both end at (1, 2) after one removal. The number of doubly marked sites increased by one in the first history and decreased by one in the second. [Follow the population](../parallel/rounds/R03/R03-B-041-A0A1W2PPD8/draft-01.md).

When a requested answer is unavailable, tell the next author why. A missing baseline needs a value. An undefined property needs an applicable subject. A lost episode needs a richer record. Conflicting constraints may admit no state at all. Preserve the answers that still follow, and carry the uncertainty into any dependent rule.

## A component a colleague can import

The following class collects the declarations in one place. A name is private unless it is declared with `published` or `publish_total`. Published names are promises that another contribution can rely on. The file is checked Python.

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

The run binds each port to an instance. The `capped` port supplies the value used in `~capped`, its logical negation. This component receives permission to contribute signed changes. The owner of F publishes its authoritative amount after combining all contributions. Republishing that amount for a marker is an alias of the owner’s value.

The first two contributors are instantiated in chapter 1's file.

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
```

The marker author's run file imports them and adds a third.

```python
added = Cell("marker_subjects", source="The marker author's own subject.")
M = added.subject("M", "marker")

marker = Marker(marker=M, end=E, capped=skeleton.capped, size=actin_in_F, supply=actin_in_L)

model = compose(patch, skeleton, exchange, added, marker)

first_start = run(
    model,
    label="membrane example, first start",
    until=3 * T,
    start={
        actin_in_F: 4 * U,
        actin_in_L: 4 * U,
        skeleton.partner: nothing,  # S separate
        skeleton.bound: False,  # A unbound
        skeleton.capped: False,  # E uncapped
        marker.holder: nothing,  # marker free
    },
    waits_start_at_zero=True,
    observe=[
        at(1 * T, actin_in_F, actin_in_L, skeleton.capped, marker.holder),
        at(3 * T, actin_in_F, actin_in_L, skeleton.capped, marker.holder),
        history(marker.attach.history, exchange.add.total, exchange.remove.total),
    ],
    expectations=expected.FIRST_START,
)

# Compare: change S from separate to associated at opening.
edited_start = first_start.changing(
    {skeleton.partner: F},
    label="membrane example, edited start",
    expectations=expected.EDITED_START,
)
```

See the [three-contributor example](17-composition.md) for the resulting history. Two runs share the same definitions. The comparison overrides only the supplied initial association.

## Values and time bases

| Kind | Example | What the caller must know |
| --- | --- | --- |
| Whole count | Three occupied sites | Domain includes zero, no fractional use |
| Divisible amount | 3 amol | Whether it includes bound material |
| Per-instance rate | 2 U/T per eligible end | Population and exposure time before multiplying |
| Total rate | 2 U/T across a patch | Already integrated over the selected population |
| Hazard | 0.2 per T while eligible | Conditional on survival, specify the origin and interruptions |
| Completed extent | Four accepted cycles during an interval | Apply the effects once. Do not multiply by time again. |
| State fraction | Half the sites currently occupied | Denominator and ascertainment |
| Probability | Half the histories have a filled slot | Sample space, dependence and what has been conditioned on |
| Identity or reference | The job that holds c1 | Who can retire it and what happens to outstanding uses |
| Set or bound | Zero or one eligible pair | Whether alternatives have weights, exclusions or shared restrictions |

Conversion can itself need model state. An amount per cell cannot be converted to concentration without volume. An ensemble mean cannot identify a particular holder by a unit conversion.

## Choose the smallest honest extension

| What changes | Author action | Existing work to revisit |
| --- | --- | --- |
| Another row of the same family | Supply data, bindings and provenance | Check unknown keys and the scope of shared defaults |
| A response to the same inputs | Replace a named pure function | Compare boundaries, units and simultaneous controls |
| A new source of history | Declare new persistent state, update law and initialization | Restart and loss of eligibility |
| A new reader needs previously discarded detail | Refine the representation or narrow the advertised question | All existing aggregates and histories |
| A change needs simultaneous agreement across components | Publish a joint rule or request a framework capability | Conflicts, ambiguous outcomes and accounting |
| A different mathematical foundation | State the replacement assumptions and what other authors can use | Rework a common comparison and identify lost questions |

A replacement names the exact declaration it retires. Reconnect dependents and check the meaning as well as the units. Adding a second equation to a system ordinarily constrains the system further. It cannot silently delete the first. A custom function that secretly commits another owner’s state prevents that owner from reconciling claims.

### What belongs in a library entry?

Give the family’s subject and scope, shared law, required bindings, parameter domains, supported forms, initial conditions, and what the caller can observe. State which claims are evidence, which values are chosen and which effects remain open. Include one small comparison that changes a result and another edit that must leave something invariant. Those two tests give the next author an immediate check on what the interface means.

## What Python forced here

- **A passage is a record with an identity.** Both readers take the same `Passage`. The second reader is a function of the first, so the sign convention is reversed in one place and no inventory is touched.
- **The template's `share` line has no counterpart.** “Stop at the first empty amount” is carried by `permitted`, which requires both amounts to be positive. [G5](../../python-framework/DECISIONS.md#what-did-not-translate)
- **`needs policy` is `open_question`.** `model.open_questions()` lists it with its owner and the facts it concerns. It is text. No declaration closes it.
- **The run's `choose` line is the default interpretation.** Continuous response and immediate settlement are recorded on the run. They do nothing until an engine reads them.
- **`instantiate skeleton(F, E, S, A)` is a constructor call.** The run author sees every subject. Other components see only what the skeleton publishes.
- **Not translated.** Three readings of when a condition matters, a reservation with a time, the kinds of value in the table of time bases, and what belongs in a library entry. [G30](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Mathematical foundations](18-foundations.md) · [Contents](README.md) · [Time and resolution of claims →](20-runtime.md)
