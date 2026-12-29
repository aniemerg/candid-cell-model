# cellmodel · a first implementation

**A first implementation of the framework in *Writing a Cell Model*, third edition · 27 December 2026**
[The third edition](interface-synthesis/third-edition/README.md) · [What the engine computes](RESULTS.md) · [Calls made while building it](CALLS.md)

The third edition proposes an interface for writing a cell model and puts every block of its notation in Python. Its package checks a description and never advances time, so every table with a time column in the edition is a hand calculation. This folder adds the missing part: an engine that runs a description through time. It follows [chapter 21](interface-synthesis/third-edition/20-runtime.md), which the edition wrote as a specification for an engine that did not exist.

The edition's own example files run here unchanged. The engine reproduces every table over time in the edition: **139 values, all in agreement** with the paper values. Where the edition says an answer is open, the engine stops at the same place and says what is missing.

The engine has one author. Three independent reviewers were each asked to break it with models of their own. They reported 24, 16 and 14 defects. Every one was confirmed and fixed, and each is kept as a test. The fixes made after the third review have not been reviewed in their turn. [What the reviews changed](CALLS.md#what-independent-review-changed), and [what is still open](CALLS.md#what-these-calls-leave-open).

## What is in this repository

| Folder | What it holds |
| --- | --- |
| [`src/cellmodel`](src/cellmodel) | The package: the notation, its checks, the engine and the results. |
| [`runs`](runs/__init__.py), [`tests`](tests) | The edition's tables computed on the engine, and the tests. |
| [`interface-synthesis/third-edition`](interface-synthesis/third-edition/README.md) | The third edition's 22 pages, with its references to unpublished material removed. Optional: nothing here needs them to run. |
| [`python-framework`](python-framework/examples) | The edition's example files and four of its Stage 2 test files, unchanged. |

The edition and its examples were written in a larger private workspace and are copied here. The edition's pages referred to earlier editions, to review rounds and to the Stage 2 package's record of decisions. Those are not published, so the references are removed from this copy.

The engine does not depend on the edition's pages. Delete that folder and everything still runs: the tests that compare a paper value with its page are skipped, and say so. The example files are different. They are the models the engine is tested on, and they stay with it.

## Run a model

A run is written as the third edition writes it. `execute()` returns a result that can be asked about any time in the run.

```python
from cellmodel import Known, T, U
from examples.ch01_filament import cells

result = cells.cell_1.execute()

assert result.status == "settled"
assert result.occurrences(cells.skeleton.cap) == Known((2 * T,))
assert result.value(cells.actin_in_F, at=1 * T) == Known(5 * U)
assert result.value(cells.actin_in_F, at=1.5 * T) == Known(5.5 * U)  # a time nobody scheduled
assert result.rate(cells.exchange.add, at=2 * T) == Known(0 * U / T)  # the cap closed at 2 T
```

The two cells of chapter 1 hold the same inventory at time 1. Only one filament can still grow, and the engine finds that from the two authors' declarations.

```python
other = cells.cell_2.execute()

assert other.value(cells.actin_in_F, at=1 * T) == result.value(cells.actin_in_F, at=1 * T)
assert result.rate(cells.exchange.add, at=1 * T) == Known(2 * U / T)
assert other.rate(cells.exchange.add, at=1 * T) == Known(0 * U / T)
```

From a shell, name a module and a run. `python -m runs` is `python -m cellmodel` with the edition's examples on the path.

```bash
uv run python -m runs examples.ch17_marker.run first_start
```

## How does assembly change a second component?

Run `uv run python -m runs.ezh1` for an independent [worked example](runs/ezh1.py) and three controls.
The biological premise is that EZH1 can act in PRC2 to methylate histone H3 at lysine 27
([UniProt Q92800](https://www.uniprot.org/uniprotkb/Q92800/entry), [Shen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2630502/)).
[Complex Portal CPX-2320](https://www.ebi.ac.uk/complexportal/complex/CPX-2320) is one example of an EZH1-containing complex.

The cell owns five amounts. Assembly moves free EZH1 and one lumped set of partners into PRC2.
Release returns both. The chromatin component reads the changing amount of assembled PRC2
and moves H3K27 sites from unmarked to methylated. Each complex can act repeatedly.

| Starting condition or change | Free EZH1 at 4 T | EZH1 in PRC2 at 4 T | Marked sites at 4 T |
| --- | ---: | ---: | ---: |
| 1 U each of free EZH1 and partners, 4 U unmarked | 0.5009 | 0.4991 | 2.3014 |
| No EZH1 | 0 | 0 | 0 |
| No partners | 1 | 0 | 0 |
| Marking activity set to zero | 0.5009 | 0.4991 | 0 |

All numbers and rate laws are illustrative. The example uses abstract units and a single pool of
available partners. It assumes one effective partner set per EZH1, pools all methylated states,
and omits other writers, mark removal, site selection and transcription. The [tests](tests/test_ezh1.py)
check the coupling and conserved amounts. They make no claim about the timing or extent of marking in a real cell.

## What changes when two contributions share the same inventory?

Run `uv run python -m runs.shared_cell --sc01` for the [SC01 example](runs/shared_cell.py).
One cell holds nine amounts. The [assembly rule](runs/prc2_assembly.py) distinguishes
two variants from [CPX-2320](https://www.ebi.ac.uk/complexportal/complex/CPX-2320)
and [CPX-2329](https://www.ebi.ac.uk/complexportal/complex/CPX-2329). Each has its own
free protein, accessory and assembled amount. Both draw on the same partner pool.
The [two writers](runs/prc2_sites.py) use the [original marking rule](runs/h3k27.py)
on the same remaining sites. The output separates cumulative marks by writer.

Compare `EZH1 only` and `Both` at the same time. Adding the second supply changes
the amount assembled by the first contribution. In `Both, writer 2 off`, the second
complex still draws partners and cannot mark sites. The [joint checks](tests/test_shared_cell.py)
trace these effects and count each unit once. The [inventory checks](tests/test_shared_inventory.py)
also show why an unknown second supply cannot stand in for zero.

The rosters leave multiplicities unresolved. Grouping four shared entries into one
set and assuming both variants operate together are illustrative choices. Both use
the same invented rates. Simultaneous requests above a ceiling share capacity in
proportion to demand. These choices demonstrate software behavior and do not
estimate relative activity or competition in cells.

## What persists after PRC2 writing stops?

Run `uv run python -m runs.shared_cell`. The [shared entry point](runs/shared_cell.py)
starts with the SC01 inventory and adds [mark turnover](runs/methylation.py),
[acetylation and reader recruitment](runs/acetylation.py), and
[chromatin accessibility and polymerase turnover](runs/accessibility.py).
The Python entry point for the full run is `runs.shared_cell.expanded`.

The first interval runs for four abstract time units. Both later intervals
start from the same computed inventory with both PRC2 writers off. One
retains methyl erasure and the other disables it. Time and cumulative
flow totals restart at zero. Compare the two intervals at the same elapsed
time to see how replacing one mark affects access and productive Pol II.

In this example H3K27 methylation falls while the H2A mark continues to
accumulate. The H2A writer retains a basal contribution and acts on a
separate pool with its own removal process. The [interval test](tests/test_shared_intervals.py)
checks the shared starting state and downstream response. Rates, pooled
marks, reader competition and accessibility links are illustrative. Productive
Pol II now supplies two modeled transcript cohorts. Run
`uv run python -m runs.expression` to trace their competition through
RNA export, translation, actin filament growth and matrix ALDH2 assembly.
Outputs are illustrative and depend on the 0.01 T numerical step.

## How long does an enzyme keep acting after synthesis stops?

Run `uv run python -m runs.shared_cell --kdm6a`. All three runs start from
the same computed nucleus when PRC2 writing stops. In the reference, ongoing
synthesis balances degradation. Switching off catalysis immediately prevents
KDM6A from removing marks. Switching off synthesis leaves existing nuclear
KDM6A available, so the methyl signal continues to decay at a slowing rate.

The [KDM6A example](runs/methylation.py) uses one active enzyme stock.
Its rate is proportional to both methylated sites and available KDM6A.
At the reference amount of 1 U it reproduces the earlier 0.3/T decay law.
The supply of 0.25 U/T and loss coefficient of 0.25/T are assumptions.
The [comparison](tests/test_shared_kdm6a.py) checks protein and site
balances and the response of the methyl reader.

When adding an enzyme, reuse the product of an existing translation or
assembly process. For missing processes, [protein turnover](runs/protein_turnover.py)
offers independent `synthesis(stock, rate, source=...)` and
`degradation(stock, rate, source=...)` components. Include each needed
component once in the owner's `parts`. Supply has units U/T and degradation
has units 1/T. Override each component's `.rate` independently.
Replace effective synthesis when explicit translation takes over.
Use the same stock as a catalytic input and keep the enzyme available
for subsequent reactions.

## An answer says how far it can be trusted

Every question returns one of these. The engine never returns a number it had to guess.

| Answer | Meaning |
| --- | --- |
| `Known(value)` | Exact. Amounts and times are fractions, computed without rounding. |
| `Bounded(low, high)` | Every admissible value lies between the bounds. |
| `Inconsistent(declarations)` | No state satisfies the listed constraints together. |
| `Unresolved(tried)` | The calculation could neither give an answer nor rule one out. |
| `Approximate(value, method)` | Integrated numerically, located by a search, or computed from something that was. `method` names every approximation the run made. A time, a flag or a rate can be approximate, as well as an amount. |
| `Alternatives(outcomes, because)` | Several histories remain and they disagree here. Each outcome is labelled with the choice that leads to it. |
| `Unknown(reason, needs)` | A decision or an input is missing, and this value depends on it. |
| `LostResolution(kept, needs)` | A recorded total covers the question, but its timing is too coarse to answer it. |
| `Inapplicable(reason)` | The question does not apply, for example a time outside the run. |

Chapter 17's marker needs the filament to reach its threshold while the end is still free. With a threshold of 6 U the marker and the cap come due at the same instant, and no author said which goes first. The engine keeps both histories and reports the open question with the time and the values the edition's own failure block could not give.

```python
from cellmodel import Alternatives
from examples.ch17_marker import run as marker

tie = marker.tie.execute()

assert tie.status == "open"
holder = tie.value(marker.marker.holder)
assert isinstance(holder, Alternatives)
assert tie.value(cells.actin_in_F) == Known(6 * U)  # both histories agree on this

print(tie.findings[0].render())
```

```text
open          unsettled-order
at            2 T
question      Does marker.attach act when skeleton.cap comes due at the same instant?
because       marker.attach needs E.capped to be false. skeleton.cap sets it to true.
needed        A priority between the two events, or a statement that both outcomes are kept.
still known   A.bound = true, E.capped = true, F.actin = 6 U, L.actin = 2 U, S.partner = F
```

A joint rule settles it. So does a statement that both outcomes are wanted.

```python
assert marker.marker_first.execute().value(marker.marker.holder) == Known("E")
assert marker.both_kept.execute().status == "alternatives kept"
```

## Which whole counts are possible?

Four copies are available. Two groups must each take at least one copy and both groups must take the same number. How many can be left free?

```python
from cellmodel import Bounded, Component, Known, balance, compose, each, run
from cellmodel import variable, whole_allocations

class Groups(Component):
    free = variable(low=0)
    left = variable(low=1)
    right = variable(low=1)
    total = balance(free + left + right, 4)
    equal = balance(left, right)

groups = Groups()
plan = run(compose(groups), label="four copies")
assert plan.solve(groups.free) == Bounded(0 * each, 2 * each)

domains = {groups.free: range(5), groups.left: range(1, 5), groups.right: range(1, 5)}
answer = whole_allocations(plan, domains)
assert isinstance(answer, Known)
assert len(answer.value.rows) == 2
assert answer.value.counts(groups.free) == (0, 2)
assert answer.value.for_count(groups.free, 1) == ()

(row,) = answer.value.for_count(groups.free, 2)
assert row[groups.left.key] == row[groups.right.key] == 1 * each
assert all(error.value == 0 for error in plan.residuals(row).values())
```

One free copy would leave 1½ per group. `solve` allows fractions in `each`. Use [`whole_allocations`](src/cellmodel/allocations.py) for a finite question about whole copies. The answer keeps every labelled allocation, so you can see which values occur together. `Known` here means the set is complete within the supplied ranges. It says nothing about which allocation actually occurred.

Supply a Python `range` of nonnegative counts for each `variable()` to search. You can fix a count with `given={groups.free: 1 * each}` if you omit it from the ranges. Both inputs override opening values. Each entry of `answer.value.rows` is a read-only mapping from variable names to quantities, including the fixed counts. Other variables retain their supplied values and units. The helper checks declared bounds and evaluates active balances at each candidate without advancing time.

An omitted input needed by a balance or its condition gives `Unknown`. If no allocation fits the stated domains, the answer is `Inconsistent`. An undefined calculation or a search above `max_candidates` gives `Unresolved`, with no partial list. The default limit is 100,000 combinations before filtering. Use this for small inventories where you can justify the ranges.

## Did the source name this copy?

Two copies share one product form. A general claim is compatible with the left compartment. Only the negative report names an individual there.

```python
from cellmodel import Cell, Evidence, EvidenceMatch, EvidenceStatus, claim, compose
from cellmodel import enables, occurs_in, on_copy, product, support

item = product("P")
inventory = Cell("inventory")
a = inventory.subject("a", "item", form=item)
b = inventory.subject("b", "item", form=item)
left = occurs_in("left")
sorting = enables("sorting")
sheet = Evidence("sheet", (
    claim(subject=item, relation=sorting, support=support("general", row=1)),
    claim(subject=item, relation=~sorting, applies=(on_copy("a"), left),
          support=support("observation", row=2)),
), source="table 1")

assert sheet.lookup(item, sorting, context=(left,)).status is EvidenceStatus.AFFIRMED
explicit = sheet.lookup(item, sorting, context=(left,), recorded=(left,))
assert explicit.status is EvidenceStatus.NEITHER

model = compose(inventory, sheet)
both = model.evidence_for(a, sorting, context=(left,))
assert isinstance(both, EvidenceMatch) and both.status is EvidenceStatus.BOTH
assert both.copy == "a" and both.form == item
assert both.denied[0].source == "table 1" and both.denied[0].claim.support.row == 2

for copy, expected in ((a, EvidenceStatus.DENIED), (b, EvidenceStatus.NEITHER)):
    answer = model.evidence_for(copy, sorting, context=(left,), recorded=(on_copy(copy.key), left))
    assert isinstance(answer, EvidenceMatch) and answer.status is expected
```

Use `context` for what the reader supplies. Every restriction on a claim must hold together. Use `recorded` to require particular qualifications on that same claim. Requiring a qualification never supplies it. Both filters apply equally to positive and negative rows. The two lists, `affirmed` and `denied`, retain the contribution name, source and original claim. The status describes the matching evidence. A conflict stays visible and a missing row supplies no negative.

`product("P")` preserves a blank form field. `product("P", exact="P")` means the source explicitly named the base form. Using `exact="a"` would assert a different product form. Use `on_copy("a")` to record individual identity. A model query by copy adds that identity to the context and resolves its bound form. A declared copy without a form binding returns `Unknown`. When querying by product alone, the model searches that exact form across contributions.

The existing `Evidence.denied` lists forms with negatives in any scope. Use [`lookup`](src/cellmodel/evidence.py) to check both signs in a given context. [Examples and tests](tests/test_evidence_lookup.py) cover duplicate source rows, changing the supplied context and copies sharing a form.
## Rates chosen by an objective

This prototype checks each aim against the variables left free in the current query. A supplied value can turn a product into a linear expression. An aim that cannot be verified as linear in the remaining variables gives `Unresolved`. [Regression tests](tests/test_affine_objectives.py) cover both cases.

Some models do not give a formula for every rate. They give balances and limits, and say that the cell does as well as it can by some measure. Chapter 10 asks that such an objective be published with its feasible set and its tie policy, and that whatever it does not settle stays a range. `objective` is that declaration. The balances and the bounds of the variables are the feasible set.

A cell takes up a sugar through two carriers. It can burn the sugar, which yields more energy and is limited by air, or ferment it.

```python
from cellmodel import Bounded, Component, Known, Variable, balance, compose, least, most
from cellmodel import objective, reads_variable, run, unit, variable

mmol, hour = unit("mmol"), unit("hour")
rate = mmol / hour

class Feeding(Component):
    source = "Invented."
    carrier_a = variable(rate, low=0, high=8)
    carrier_b = variable(rate, low=0, high=8)
    left_outside = variable(rate, low=0)
    burned = variable(rate, low=0, high=4)            # air allows no more
    fermented = variable(rate, low=0)
    energy = variable(rate, low=0)
    supply = balance(carrier_a + carrier_b + left_outside, 10 * rate)
    sugar = balance(carrier_a + carrier_b, burned + fermented)
    made = balance(energy, 12 * burned + 2 * fermented)

class MostEnergy(Component):
    source = "Invented."
    energy: Variable = reads_variable(rate)
    aim = objective(most(energy))

feeding = Feeding()
alone = run(compose(feeding), label="limits only")
assert alone.solve(feeding.energy) == Bounded(0 * rate, 60 * rate)

best = run(compose(feeding, MostEnergy(energy=feeding.energy)), label="most energy")
assert best.solve(feeding.energy) == Known(60 * rate)
assert best.solve(feeding.fermented) == Known(6 * rate)
assert best.solve(feeding.carrier_a) == Bounded(2 * rate, 8 * rate)
```

The limits alone give a range for everything. The objective pins the energy and the split between burning and fermenting. It says nothing about which carrier brings the sugar in, so each carrier keeps a range. A solver that returned one number there would have made that choice for the author.

A later aim is the tie policy. It chooses among the states that already do best by the aims before it.

```python
class ThenSpareB(Component):
    source = "Invented."
    energy: Variable = reads_variable(rate)
    carrier_b: Variable = reads_variable(rate)
    aim = objective(most(energy), least(carrier_b))

settled = run(compose(feeding, ThenSpareB(energy=feeding.energy, carrier_b=feeding.carrier_b)), label="settled")
assert settled.solve(feeding.carrier_a) == Known(8 * rate)
assert settled.solve(feeding.carrier_b) == Known(2 * rate)
```

| Situation | Answer |
| --- | --- |
| The aims leave one value | `Known`, as an exact fraction |
| The aims leave several | `Bounded`, with the exact ends |
| Nothing limits an aim | `Unknown`, naming the aim and what would limit it |
| No state satisfies the balances and bounds | `Inconsistent` |
| An aim or a balance is not a straight line in the unknowns | `Unresolved` |
| Two objectives and nothing orders them | `Unknown`, and the check reports `unordered-objectives` |

**Over time.** A flow may read a rate the objective chooses. The engine then chooses afresh at every evaluation, from the amounts as they are. [`test_objectives.py`](tests/test_objectives.py) grows a culture this way: the supply of sugar falls as the sugar is eaten, the cells ferment while air is the limit, and the run agrees with an independent solution to 1 part in 10⁷. When too little sugar is left to meet the cell's upkeep, no rates satisfy the balances. The run stops there and says so, because the model does not say what a starved cell does.

A flow that reads a rate the objective leaves a range for is an open question, `undecided-rate`. What does not depend on that rate is still computed.

What the prototype does not do:

- The engine works in exact fractions with a dense simplex. That suits tens of unknowns. For more, the [floating-point core](#a-floating-point-core-for-plain-kinetics) chooses with HiGHS on a window.
- An aim must be a straight line in the unknowns.
- A range is not carried through time. A stock fed by an undecided rate is `Unknown`, where chapter 10 asks for its range.
- An objective applies throughout. It cannot yet be limited to a condition, as a balance can with `during`.
- Without an objective, an unknown that only the bounds pin down is still not recovered during a run.

## Sampled response and numerical steps are different things

A run can sense its rates on a schedule and hold them between. That is a statement about the biology. A numerical step is a method, and the result labels it as an approximation. Chapter 19 makes the distinction with a table, and the engine reproduces it.

```python
from fractions import Fraction

from cellmodel import Approximate, amol, left_edge, s
from examples.ch19_foundations import pump as relations

N = relations.pump.N  # sodium inside

sensed = relations.two_seconds.sensed(every=1 * s).execute()
assert sensed.value(N) == Known(13 * amol)

continuous = relations.two_seconds.execute().value(N)
assert isinstance(continuous, Approximate)
assert round(float(continuous.value.value), 5) == 15.55667

quarter = relations.two_seconds.solved_by(left_edge(Fraction(1, 4) * s)).execute().value(N)
assert isinstance(quarter, Approximate) and round(float(quarter.value.value), 3) == 15.002

# A finer numerical step does not move the instants at which the pump senses.
both = relations.two_seconds.sensed(every=1 * s).solved_by(left_edge(Fraction(1, 4) * s)).execute()
assert both.value(N) == Known(13 * amol)
```

## Stop, save and resume

A result can be saved at its end and continued later. Work completed before the checkpoint is not replayed, and a wait in progress keeps the time it has earned. A result that keeps several histories saves all of them, and `saved(history=1)` saves one alone.

```python
from cellmodel import Saved

half = cells.cell_1.execute(until=1.5 * T)  # adducin bound at 1 T, so the cap is half earned
text = half.saved().to_json()

resumed = cells.cell_1.resume(Saved.from_json(text))
assert resumed.occurrences(cells.skeleton.cap) == Known((2 * T,))
assert resumed.value(cells.actin_in_F) == Known(6 * U)
```

## Read a completed transfer

Two records agree that 4 U moved from A to B over 2 T. Only the first tells us how much moved in the second half.

```python
from cellmodel import IntervalTotal, Known, LostResolution, T, TransferRecord, U, Unknown

split = TransferRecord("A", "B", (
    IntervalTotal("first", 4 * U, since=0 * T, until=1 * T),
    IntervalTotal("second", 0 * U, since=1 * T, until=2 * T),
))
whole = TransferRecord("A", "B", (
    IntervalTotal("combined", 4 * U, since=0 * T, until=2 * T),
))
assert split.total() == whole.total() == Known(4 * U)
assert whole.mean_rate() == Known(2 * U / T)
assert split.total(since=1 * T) == Known(0 * U)
assert isinstance(whole.total(since=1 * T), LostResolution)

receipt = TransferRecord("A", "B", (IntervalTotal("return", -1 * U),))
assert receipt.change("A") == Known(1 * U)
assert receipt.change("B") == Known(-1 * U)
assert isinstance(receipt.mean_rate(), Unknown)
```

Use [`TransferRecord`](src/cellmodel/intervals.py) for a single route. Positive amounts move from the first endpoint to the second. A negative amount reverses the sign of both changes. A net zero leaves gross traffic unknown. Each occurrence name must be unique within its record. Give the intervals in any order, keeping overlapping descriptions in separate records.

`total`, `change` and `mean_rate` accept `since` and `until`. Omitted ends default to the record's boundaries. Use positive durations, one time unit and one amount unit per record. `change` accepts an endpoint name or a stock with that name and checks the stock's unit when the amount is known.

A window that cuts through a recorded total gives `LostResolution`. Use `unknown(reason)` for a missing amount. A missing amount or gap in the requested window gives `Unknown` even when a finer record would also be needed. A single occurrence without times still gives a whole total and endpoint changes.

Reading a record leaves the stocks untouched. A mean rate describes the whole window. To replay events inside it, supply a separate model for how the transfer proceeds over time.

## Write a small model

A component is a typed class. It names what it reads, what it publishes and what governs each change. The run supplies the start. Nothing in the component says when to look: the engine finds the instant the level reaches 3 U, and the wait that follows.

```python
from cellmodel import Cell, Component, Stock, Subject, compose, event, external, flag, flow, held
from cellmodel import published, reads_amount, role, run


class Tank(Component):
    source = "Invented for this page."

    tank: Subject = role("tank")
    level: Stock = reads_amount(U)

    full = published(flag(on=tank))
    confirmed = published(flag(on=tank))

    fill = flow(source=external("tap"), target=level, rate=2 * U / T)
    reach = event(when=level >= 3 * U, sets=[full.to(True)])
    confirm = event(after=held(full, 0.5 * T), sets=[confirmed.to(True)])


cell = Cell("cell")
subject = cell.subject("tank", "tank")
water = cell.stock(subject, "water", U)
tank = Tank(tank=subject, level=water)

filling = run(
    compose(cell, tank),
    label="a tank",
    until=4 * T,
    start={water: 0 * U, tank.full: False, tank.confirmed: False},
    waits_start_at_zero=True,
)
filled = filling.execute()

assert filled.occurrences(tank.reach) == Known((1.5 * T,))
assert filled.occurrences(tank.confirm) == Known((2 * T,))
assert filled.value(water) == Known(8 * U)
```

Leave out a starting value and the run is refused with the question it needs answered. Leave out a decision that only matters later, and the run proceeds until it matters.

## Run independent experiments with Process Bigraph

Use the optional `bigraph` extra to connect complete runs of this package to a [Process Bigraph](https://pypi.org/project/process-bigraph/) workflow. The adapter calls the package Candid, as the repository's name does. Each Step calls `Run.execute()` once and asks the supplied observer for named answers. Candid owns physical time, including when to sample, how to settle simultaneous events and which histories to keep. A downstream Step can read the report without advancing the cell again.

Try two versions of the marker experiment from the repository root.

```bash
uv run --extra bigraph python - <<'PY'
import runs  # make the edition's examples available
from cellmodel import Alternatives, Known, U
from cellmodel.bigraph import Experiment, run_experiments
from examples.ch01_filament import cells
from examples.ch17_marker import run as marker

def observe(result):
    return {
        "amount": result.value(cells.actin_in_F),
        "holder": result.value(marker.marker.holder),
    }

reports = run_experiments({
    "tie": Experiment(marker.tie, observe),
    "cap first": Experiment(marker.cap_first, observe),
})
tie = reports["tie"]
assert tie.status == "open"
assert tie.answers["amount"] == Known(6 * U)
assert isinstance(tie.answers["holder"], Alternatives)
assert reports["cap first"].status == "settled"
PY
```

A `Report` carries the experiment name, status, physical start and end times, history labels, findings and the selected answers. A refused run has findings and no observations. Other jobs can finish. A run with no clock is not a complete run, and is turned away before any job starts. Observer and transport errors propagate. Use `workers=2` with `run_experiments` to opt into threads when all the runs and observers are independent and thread-safe.

For an existing workflow, call `register_experiments(core, experiments)` from [`cellmodel.bigraph`](src/cellmodel/bigraph.py). Wire the `experiment` input of `local:CandidExperiment` to a string naming a registered experiment and the `report` output to an `overwrite[string]` store. A [downstream Step](tests/test_bigraph.py) can read `Report.from_json(payload, expected="tie")`. A different name raises an error.

Reports use a versioned JSON format. The [codec](src/cellmodel/_bigraph_codec.py) preserves the nine answer kinds, units, exact fractions, diagnostic records, completed transfers, tuples and string-keyed mappings. It rejects unsupported objects, including bare floats. Choose a question on the result instead of returning the entire result. Runs and observation functions stay in the trusted local Python process. The graph alone cannot recreate them on another worker. This adapter supports complete runs with inputs known in advance. It does not exchange feedback during integration.

## Check it yourself

You need [uv](https://docs.astral.sh/uv/) and Python 3.12 or later. Run these in the repository's root.

```bash
uv sync
```

```bash
uv run mypy
```

```bash
uv run pytest
```

```bash
uv run python -m runs.tables --check
```

The last command recomputes [RESULTS.md](RESULTS.md) and fails if the page is out of date or any value differs from the edition's. Without `--check` it rewrites the page.

Add the optional workflow tests with `uv run --extra bigraph pytest`. The core remains usable without the extra. The report format and what a Step does with one run are tested without it.

| File | What it checks |
| --- | --- |
| [`test_edition_surface.py`](tests/test_edition_surface.py) | Every block of text the edition prints comes out of this package unchanged. Four Stage 2 test files run here unchanged, except the one test that asserted no engine exists. Stage 2's other tests compare the three shapes of Stage 1, and this package keeps only the chosen one. |
| [`test_tables.py`](tests/test_tables.py) | Every table over time in chapters 1, 7, 9, 10, 13, 14, 17, 18 and 19. |
| [`test_bigraph.py`](tests/test_bigraph.py), [`test_bigraph_codec.py`](tests/test_bigraph_codec.py) and [`test_bigraph_tables.py`](tests/test_bigraph_tables.py) | Local workflows, typed observations and all 139 worked values rebuilt from reports. |
| [`test_bigraph_report.py`](tests/test_bigraph_report.py) | With no workflow framework installed: every run in the example files, every open run and every question of the worked tables, each reported as it answers directly. Reports that contradict themselves, and a run with no clock. |
| [`test_interpretation.py`](tests/test_interpretation.py) | Chapter 21's rules, on small invented models: thresholds, waits and interruptions, same-instant conflicts, empty sources, boundaries with no continuation, unknown inputs, refusals. |
| [`test_saved_state.py`](tests/test_saved_state.py) | Chapter 21's table of nine repeatable checks of a saved state, one test or more for each row. |
| [`test_engine_edges.py`](tests/test_engine_edges.py) | Supplied changes, sensing schedules, sharing policies, accuracy, effort limits, saving an open result. |
| [`test_whole_allocations.py`](tests/test_whole_allocations.py) and [`test_whole_kits.py`](tests/test_whole_kits.py) | Exact sets of counts, all allocations that produce each count, and the limits of a finite search. |
| [`test_intervals.py`](tests/test_intervals.py) | Signed transfers, endpoint changes, mean rates, missing windows and queries finer than the retained record. |
| [`test_review.py`](tests/test_review.py) | Every defect that the first independent review found, as the model that showed it. |
| [`test_review_two.py`](tests/test_review_two.py) | The same for the second review, which ran after the first review's defects were fixed. |
| [`test_review_three.py`](tests/test_review_three.py) | The same for the third review, which tried the places where the engine's parts meet: a threshold crossed slowly, one that pushes back, a run stopped just after an event. |
| [`test_kinetics.py`](tests/test_kinetics.py) | The floating-point core against closed forms, against the engine on a run of the edition, and its written-out Jacobian against differences. |
| [`test_objectives.py`](tests/test_objectives.py) | Rates chosen by an objective: exact values and ranges, a tie policy, an independent solver on the same network and on random problems, and a culture that runs on the chosen rates. |

[`test_results_document.py`](tests/test_results_document.py) keeps RESULTS.md current, checks each paper value against the page it is cited from, and runs the command line. [`test_readme.py`](tests/test_readme.py) runs the Python on this page.

## What is computed

| Chapter | Table | How the engine gets it |
| --- | --- | --- |
| [1](interface-synthesis/third-edition/01-filament.md) | Two cells read at 1 and 3 | Exact. Rates are constant between events, so every amount and time is a fraction. |
| [7](interface-synthesis/third-edition/07-functions.md) | One control on production or on removal | Exact, with rates sensed once per second and held. |
| [9](interface-synthesis/third-edition/09-histories.md) | Captured probability, one and two receptors | Numerical integration of three laws. |
| [10](interface-synthesis/third-edition/10-sharing.md) | Two claimants under two policies | Exact. The stock's emptying is located as a threshold. |
| [13](interface-synthesis/third-edition/13-physics.md) | Pump intervals, ions and charge crossed | Exact, with rates sensed once per second and held. |
| [14](interface-synthesis/third-edition/14-motion.md) | Arrival under two loads, and a receiver that moves | Exact. The speed is recovered from the force balance at each instant. |
| [17](interface-synthesis/third-edition/17-composition.md) | The marker joins, and the tie at 6 U | Exact, with alternatives kept at the tie. |
| [18](interface-synthesis/third-edition/time.md) | One calcium balance written two ways | Exact for the slow pump. Numerical for the fast one. Both descriptions give the same table. |
| [19](interface-synthesis/third-edition/18-foundations.md) | Continuous response, and the table of steps | Numerical integration. The left-edge method at five step sizes. Sensed runs stay exact. |

[RESULTS.md](RESULTS.md) lists every value beside the paper value. It also lists seven runs that the edition leaves open, with the finding and the time the engine reports for each.

## How a run is read

The engine follows chapter 21 section by section. [`engine.py`](src/cellmodel/engine.py) is one class, and its methods carry these names.

**Before time starts.** The Stage 2 checks run first. A description with an error is refused, and the refusal lists what the checks found. The supplied state is the state just before opening. Actions already due act at the origin, so the first settled report can differ from the supplied state. A fact with no starting value is unknown, and so is whatever reads it.

**Between two changes.** The engine finds the next of these: a supplied change, a sensing instant, a completed wait, a threshold in any condition a rate or an event reads, an amount reaching empty, a law reaching its stopping condition, or the horizon. If no rate in force reads an amount that is moving, the stretch is advanced exactly. Otherwise the amounts involved are integrated with an adaptive Dormand–Prince method. A comparison that is a straight line in amounts that are not being integrated is solved for exactly, even beside integration. A comparison that reads an integrated amount is watched at every point the method tries, approached with shorter steps so that a rate that jumps is not integrated across, and then located by bisection. A comparison that is not a straight line, such as a product of two amounts, is searched for and labelled approximate. Work earned on the stretch is credited once. A report inside the stretch evaluates the solution there and gives no opportunity to act.

**At an instant.** The six responsibilities of chapter 21's table, in order.

| Order | Chapter 21 | Here |
| --- | --- | --- |
| 1 | Finish the preceding work and install due external inputs | `install`. A supplied change applies from its stated time. |
| 2 | Collect due claims on the same state | `_due`. Every due event is judged on one common state. Equality qualifies for `>=`. A strict `>` acts at the boundary instant, judged with the others like it on the state just after. |
| 3 | Resolve incompatible use and changed eligibility together | `_arrange`. A priority rule defers the later event. With `either_order`, or with no rule, each admissible order becomes its own history. With no rule the result is also marked open, with a finding for every pair. An event that the others defeat only together is treated the same way. |
| 4 | Apply accepted effects together once | `_apply`. Facts nobody set are untouched. |
| 5 | Reconsider newly enabled actions at this time | The loop in `_settle`. A state that comes back is reported as having no stable state. |
| 6 | Publish the settled state and active laws, then report | `enter` finds the laws in force just after the instant. Either side of an instant can be asked for. |

**What the engine will not decide.** It makes no choice an author left open. Each of these produces a finding with the time, the rules involved and what is needed, and the values that depend on it become unknown from that time on. Everything else is still answered.

| Finding | When |
| --- | --- |
| `unsettled-order` | Two events come due together, one defeats the other, and no rule orders them. Both histories are kept. |
| `unshared-stock` | Two contributors draw on one stock and no owner publishes a policy. |
| `unranked-claimants` | A priority policy leaves out two claimants who together want more than remains, and something does remain. |
| `joint-grant` | One claimant draws on two stocks, each with its own policy, and both are short. |
| `negative-capacity` | The capacity a policy states has gone below zero. |
| `unsettled-control` | Two controls replace the same rate. |
| `overdrawn-stock` | An amount is empty, a rate still takes from it, and no rate states a rule for an empty source. |
| `no-continuation` | At a boundary every choice of rates contradicts the direction it produces, or leaves the amounts resting on a boundary where the other choice applies. A feed against a faster drain that switches on at a threshold ends this way. So does a drain written to run while `level >= mark`, at the mark. Written `level > mark` it stops there. |
| `circular-priority` | Every event due at an instant is to wait for another, as with `a` before `b`, `b` before `c` and `c` before `a`. None acts. |
| `accumulating-changes` | Forty changes in a row have each come sooner than those before, and the latest gap is a billionth of the time they took together. |
| `no-stable-state` | The immediate actions at one instant bring the same state back. |
| `missing-history` | A wait is already counting at the start and its age was not supplied. |
| `depends-on-unknown` | A starting value is unknown or supplied only at a later time, and something reads it. |
| `conflicting-balances`, `unresolved-balances` | The relations in force cannot all hold, are not linear in the unknowns, or read a value that is no longer known. |
| `undecided-rate` | A rate reads an unknown that the balances, and the objective if there is one, leave a range for. |
| `unordered-objectives` | Two objectives are declared and nothing says which comes first. Neither chooses anything. |
| `undefined-rate` | A rate has no value in the state at an instant, for example because it divides by an amount that is zero. |
| `integration-stopped` | A rate could not be evaluated part way through a numerical stretch. |
| `effort-limit` | A limit on work was reached. The finding says that the limit alone proves nothing. A smooth law followed for some 600,000 of its own time constants ends this way. |

A description that cannot be run at all is refused before time starts: a Stage 2 error, a rate or a wait in another time unit, a wait of less than no time, a supplied change dated before the start, two laws for the rate of change of one quantity, or two rules for one pair of events that contradict each other.

## A floating-point core for plain kinetics

This prototype checks the units of user functions during evaluation and slope estimation. If no rate can be chosen, the opening amounts and any known bounds remain available. The rate query returns `Unknown`. The solver also [checks inside each integration step](tests/test_depletion.py) for a stock that went below the rounding floor and recovered before the next sample.

The engine works out every rate as an exact fraction. That reproduces the edition's tables, and it does not scale. A published signalling model of 914 amounts and 2,434 reactions, translated mechanically into this notation, passed every check and then did not get through its opening instant in fifteen minutes. [`kinetics.py`](src/cellmodel/kinetics.py) compiles the same description to floating-point source, writes out how every rate responds to every amount, and hands both to a stiff solver.

```python
from cellmodel.kinetics import integrate
from examples.ch13_physics import run as physics

found = integrate(physics.two_seconds)       # chapter 13's pump, responding continuously
exact = physics.two_seconds.execute()        # the same run on the engine
inside = "inside.Na"
assert found.status == exact.status == "settled"
assert abs(float(found.value(inside).value.value) - float(exact.value(inside).value.value)) < 1e-8
assert "stiff numerical integration (Radau) in floating point" in found.value(inside).method
```

It runs only what needs no decision at an instant: stocks, flows and cycles whose rates are formulas with no condition. A description with an event, a wait, a control, a sharing policy, a law or a sensing schedule is refused with its reasons, and still runs on the engine. Five of the edition's 32 runs are plain kinetics.

The following measurements on the large model used a tolerance of 1e-9 and predate the checks for depletion inside each step.

| Run | Radau, the default | BDF |
| --- | --- | --- |
| A resting cell, one simulated day | 3.0 s | 0.9 s |
| A resting cell, three days | 3.4 s | 1.0 s |
| Growth factor and insulin added, one hour | 5.1 s | 2.2 s |
| Growth factor and insulin added, three days | 5.8 s | 1.6 s |
| A stimulated day, stopped and restarted every 30 s | 130 s | 88 s |
| Largest difference from an independent solution, relative | 9 parts in 10¹⁰ | 8 parts in 10⁹ |

The independent solution parses the model's equations by itself and integrates them with another method. It was compared at one hour and at one day for the resting cell, and at one hour for the stimulated one. Restarting BDF every 30 s costs it accuracy: after a day it is about 5 parts in 10⁶ from the uninterrupted run. Radau takes one step at a time and loses nothing.

**Rates an objective chooses.** A rate may read an unknown that the balances and an [objective](#rates-chosen-by-an-objective) choose. The engine chooses afresh at every evaluation, in exact fractions. This core has HiGHS choose at the start of each window and holds the choice to the window's end. That is a numerical method. Every answer names it, and its error falls in step with the window.

```python
from fractions import Fraction
from tests.test_objectives import culture, h

batch, metabolism, sugar, acid, mass = culture(20, Fraction(1, 2))
held = integrate(batch, choose_every=Fraction(1, 100) * h)
by_engine = batch.execute()
assert abs(float(held.value(mass).value.value) / float(by_engine.value(mass).value.value) - 1) < 1e-5
assert held.value(mass).method.endswith("with the chosen rates found by HiGHS every 1/100 h and held between")
```

| Window, for half an hour of the culture | Choices | Time | Largest difference from the engine, relative |
| --- | --- | --- | --- |
| 1/10 h | 5 | 0.3 s | 4 parts in 10⁵ |
| 1/100 h | 50 | 0.5 s | 4 parts in 10⁶ |
| 1/1000 h | 500 | 4.8 s | 4 parts in 10⁷ |
| 1/10000 h | 5,000 | 48 s | 3 parts in 10⁸ |

It keeps the engine's candour. A rate that the objective leaves a range for stops the run with `undecided-rate` and the two ends. Balances that no rates can satisfy stop it with `conflicting-balances`. Nothing is solved in exact fractions on this path, so its size is not limited by them. A synthetic network of 14,196 unknowns and 8,401 balances, written in the notation, was declared, checked and compiled in under a second. One choice of its rates took about 2 s. That network is random one-to-one conversions along a backbone. It shows that the pipeline carries the size, and says nothing about a real network.

**Two models in one run.** As a probe, outside this repository, the large signalling model was composed with a small invented metabolism through shared stocks. Each of its 137 translation reactions was made to spend amino acids from a pool and to slow as the pool empties. The metabolism fills that pool at a rate its objective chooses. The sugar it may take up rises with active AKT, an amount the signalling model changes. The coupling is invented to exercise the mechanics and is not a claim about biology.

The 2,436 rates and 7 chosen unknowns were composed, checked and compiled in 1.2 s. At rest the metabolism is limited by sugar, makes 0.68 of what translation asks for, and the pool falls. With growth factor and insulin added, active AKT rises about seventyfold in ten minutes, the metabolism makes twice as much, and the pool rises. An independent solution, with HiGHS choosing at every evaluation and SciPy integrating, was compared at ten simulated minutes over all 775 changing amounts.

| Window | Resting: time, largest relative difference | Stimulated: time, largest relative difference |
| --- | --- | --- |
| 30 s | 2.3 s, 1 part in 10⁵ | 3.8 s, 5 parts in 10³ |
| 3 s | 9.7 s, 1 part in 10⁶ | 10.7 s, 4 parts in 10⁴ |
| 0.3 s | not run | 72 s, 4 parts in 10⁵ |

The independent solution took 103 s at rest and 332 s stimulated. Where the signalling moves fast, a choice held for 30 s is half a percent out.

**Published networks.** As further probes, outside this repository, two published metabolic networks were read as data and written in the notation: a variable for each reaction, a balance for each metabolite, and the file's own objective. Nothing in either file was executed. One metabolite can take part in thousands of reactions, and [`total`](src/cellmodel/expr.py) writes a sum that long.

*The E. coli core network*, of 95 reactions and 72 metabolites. Its best growth is exactly 686440/785471 per hour, found in 1.5 s. HiGHS on the matrix gives the same number to 16 digits. With growth at its best, the exchange of glucose, oxygen and carbon dioxide each have one value. Two reactions that form a loop are left as ranges, and they are the ranges HiGHS finds. Then a batch culture was run on the floating-point core, with glucose uptake following the glucose left, limited air, and the least acetate as the tie policy. After four hours it was compared with an independent solution.

| Window | Choices | Time | Largest relative difference |
| --- | --- | --- | --- |
| 1/10 h | 40 | 0.6 s | 1 part in 10³ |
| 1/100 h | 400 | 6.1 s | 1 part in 10⁴ |
| 1/1000 h | 4,000 | 59 s | 9 parts in 10⁶ |

*Human-GEM*, of 12,677 reactions and 8,349 metabolites. It was read in 0.3 s, declared, composed and checked in 0.7 s, and compiled in 0.6 s. The best value of its objective took 1.2 s and equals the answer of HiGHS on the matrix to every digit printed. The file leaves every exchange open, so that value says nothing about a cell.

**Human-GEM with the signalling model.** Human-GEM then took the place of the small invented metabolism in the run above. These changes were made to it, all invented for the probe and none a claim about biology:

- Nothing is taken up from outside but water, phosphate, protons, a limited supply of oxygen and of each amino acid, and glucose.
- A reaction turns the twenty amino acids, in equal parts and at a cost in ATP, into the pool that translation spends. Another spends ATP on upkeep.
- The glucose it may take up rises with active AKT, and it makes less as the pool fills.

The run has 775 changing amounts and 12,681 chosen unknowns. It was declared, composed, checked and compiled in 3.2 s, and one choice takes about a second. At rest the network takes all the glucose it is allowed and makes 0.68 of what translation asks for. With growth factor and insulin added it makes twice as much within five minutes, and takes less glucose than it is allowed.

An independent solution reads the network with its own parser, has HiGHS choose at every evaluation, and integrates with SciPy. It took about six minutes for each case. The comparison is after two simulated minutes, over the amounts larger than one molecule: 248 at rest and 328 stimulated. The core reports smaller ones as none.

| Window | Resting: time, largest relative difference | Stimulated: time, largest relative difference |
| --- | --- | --- |
| 30 s | 4 s, 2 parts in 10⁶ | 5 s, 2 parts in 10² |
| 3 s | 33 s, 1 part in 10⁷ | 29 s, 2 parts in 10³ |
| 0.3 s | not run | 278 s, 2 parts in 10⁴ |

In the two minutes after the growth factor arrives the choice changes fast, and one held for 30 s is 2% out. None of this uses a published medium or published rates of exchange, and no result was compared with a measurement.

What the prototype does not do:

- A choice is several separate calls to HiGHS, each from a cold start. A real network will need a solver that is kept warm between windows.
- A balance that applies only under a condition is refused here.
- A supplied starting value for a chosen unknown is not checked against the balances.
- It returns a small `Trajectory`, with the value of an amount and the rate of a flow at a time. It records no transfers, saves no state and keeps no alternatives.
- It needs SciPy, in the `stiff` dependency group. The reference engine has no dependencies.
- Where a rate takes a stock below zero it stops and says so. Deciding what happens at an empty stock is the engine's work.
- An author's Python function is called through quantities, as declared, and its slope is measured by a small difference.
- Its rule for the error allowed near nothing is simpler than the engine's ([C56](CALLS.md#numbers)).
- The large model's gene expression is random and is updated every 30 s while the rest responds continuously. Neither can be written in the notation yet, so only its deterministic equations were run.

## What is not implemented

Each of these is open in the third edition as well. None is hidden behind a default.

- **Chance over time.** No stochastic hazard, no weights on alternatives, no distribution over histories. Alternatives are kept as a set. Chapter 9's one-shot choices are computed by the Stage 2 `Chance` type and are not connected to the engine.
- **Voltage, capacitance and current.** The engine counts charge crossed as an amount. It owns no voltage.
- **General nonlinear solving.** `Run.solve` leaves nonlinear relations and nonlinear aims unresolved. [Finite whole counts](#which-whole-counts-are-possible) can be checked by evaluating each candidate directly.
- **A supplied interval total** that must be split over a finer profile. Only a value at a stated time can be supplied.
- **Grants of whole items, reservations and remainders during a run**, and a holder that two components may claim. A static allocation lists possibilities without granting anything.
- **A threshold inside a rate's Python function.** The engine locates thresholds in published conditions. A test inside the `@function` code of a rate is honoured when the rate is evaluated, and the instant it flips is not searched for. [C14](CALLS.md#at-an-instant)
- **A guarantee for conditions that are not straight lines.** A condition through a product or a function is sampled at 256 points along each stretch. An excursion narrower than the spacing that shows no turn at those points is missed, and nothing reports that it was. [C14](CALLS.md#at-an-instant)
- **A tolerance on times, or on a whole run.** The tolerance is on amounts and on each numerical step. Where an amount is nearly level as it crosses a threshold, the time of the crossing is less accurate than the tolerance. Over a long run the errors of the steps add up. An amount that starts from nothing at a located time is known no better than that time. [C46, C25](CALLS.md#numbers)
- **A method for stiff systems and very long runs.** The integrator is explicit. A fast stage that empties a stock is handled, because an amount too small to tell from nothing is recorded as nothing. A smooth law followed for more than some 600,000 of its own time constants is not, and ends in an `effort-limit` finding after about twenty seconds. [C30, C47](CALLS.md#numbers)
- **An amount that recovers from almost nothing.** Below a thousandth of the tolerance times its largest size an amount is recorded as zero. A model in which it would grow back from there is not followed correctly, and a threshold set below that size acts when the amount reaches that size. [C47](CALLS.md#numbers)
- **A rate that holds amounts on a threshold.** Where the far side of a threshold pushes the amounts back, the engine reports `no-continuation` at the first arrival. It does not work out the rate at which they would be held there. [C19](CALLS.md#what-nobody-decided)
- **A threshold that is only touched.** An integrated amount that reaches a threshold without passing it may not trigger the event, and the answer is then an approximate "never". [C25](CALLS.md#numbers)
- **An order for two changes closer together than crossings are located.** They are settled at one instant, and if they conflict the result is an open question. [C42](CALLS.md#numbers)
- **A joint settlement of two sharing policies.** One claimant cut by two policies at once is reported and left open. [C41](CALLS.md#what-nobody-decided)
- **Enumerating the possible ages of a wait** whose history is missing. Its event is reported as undecided.
- **The record chapters.** Chapters 2 to 6, 8, 11, 12, 15 and 16 describe records and questions about them. They pass their Stage 2 tests here and have no engine behind them.
- **Space, frames and division** beyond what the edition's examples use.

The engine is written for clarity and for exact answers. It is pure Python with no dependencies and has not been tuned for speed. The whole test suite runs in about twenty seconds.

## What changed from the Stage 2 package

The package was copied from the Stage 2 package and extended. The Stage 2 package remains the record of Stage 2 and is not part of this repository.

| File | Change |
| --- | --- |
| [`engine.py`](src/cellmodel/engine.py), [`result.py`](src/cellmodel/result.py), [`numeric.py`](src/cellmodel/numeric.py) | New. The engine, the result and its questions, and one integration step. |
| [`components.py`](src/cellmodel/components.py) | Was `shapes/classes.py`. The two shapes Stage 1 did not choose are dropped. |
| [`model.py`](src/cellmodel/model.py) | `Run.execute`, `Run.resume`, `Run.sensed`, `Run.solved_by`. A finding can carry a time. `ExecutionRefused`. |
| [`description.py`](src/cellmodel/description.py), [`expr.py`](src/cellmodel/expr.py) | A condition publishes each comparison as a margin whose zero the engine can locate. |
| [`answers.py`](src/cellmodel/answers.py) | `Approximate` and `Alternatives`. |
| [`linear.py`](src/cellmodel/linear.py), [`units.py`](src/cellmodel/units.py) | Solve for all unknowns at once. Register a time unit. |
| [`__main__.py`](src/cellmodel/__main__.py) | Executes a run. `--describe` gives the Stage 2 behaviour. |

The examples are the edition's own files, kept unchanged in [`python-framework/examples`](python-framework/examples). [`runs/`](runs/__init__.py) reads them from there, so the files that build the edition's pages are the files executed here. The 27 example files that compare the three shapes of Stage 1 need the Stage 2 package and are left out.

## What was verified

On 27 December 2026, in a fresh clone of this repository, with Python 3.13.

| Check | Result |
| --- | --- |
| `uv run mypy` (strict, over the package, `runs/` and `tests/`) | No issues in 51 source files |
| `uv run pytest` | 665 passed, two workflow test modules skipped |
| `uv run --extra bigraph pytest` | Not run on this version. The two skipped modules hold six tests, which passed when the adapter was written. Its reviewer did not install the extra, and [says why](CALLS.md#results). |
| `uv run python -m runs.tables --check` | Current. 139 of 139 values agree. |
| The 16 blocks of text the edition prints | Reproduced unchanged |
| The Stage 2 tests of the core and of the record, structure and law chapters | 70 of 71 run here unchanged and pass. The other asserted that no engine exists. |

The third edition's pages say what they said when they were written. Where a page says that a table is a hand calculation or that no engine exists, that statement describes the Stage 2 package. [RESULTS.md](RESULTS.md) is where the computed values are.
