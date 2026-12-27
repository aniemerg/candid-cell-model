# Writing a cell model

**Third edition · The second edition's notation in Python · 26 December 2026**  
[Second edition](../second-edition/README.md) · [The Python package](../../python-framework/README.md) · [Search the molecular survey](../second-edition/explore.html) · [First edition](../first-edition/README.md)

Two cells contain the same amount of actin. The same proteins are bound to both filaments. One filament can still grow. What must the author of the membrane skeleton tell the author of actin exchange?

[Start with the two cells](01-filament.md). Once you can explain the difference, [give the model a third contributor](17-composition.md). An entirely ordinary request for a marker turns up a conflict that neither original author had to settle.

## What this edition proposes

Describe the biology in a form another author can use to determine a history of the cell, a distribution over histories, or the limits of what follows. Each contribution should say **what it refers to, what it can change, what governs that change and what it promises to other contributors**. The framework has to reconcile claims on the same material, carry the right memory forward and expose the consequences of a change at the time another process can use them.

This edition keeps the second edition's chapters, biology and numbers. Every block of its notation is now Python, copied from a file that imports and type-checks. The package behind those files checks a description and answers questions about a supplied state. **It does not advance time.** There is still no executable cell model. Every result over time in these pages is the second edition's hand calculation, and each page says so where it matters. The term *author* includes an agent translating a molecular record into a contribution. All example rates, timings, geometries and inventories are teaching assumptions unless explicitly identified as supplied observations.

## How this edition is made

`build.py` writes each page from three things: the second edition's prose, a list of changes for that chapter under [`changes/`](changes/), and code copied from [`python-framework/examples`](../../python-framework/examples/). Tests fail when a page is out of date, when a Python block does not come from a checked file, or when a printed result differs from what the package prints now. To audit a translation, read its change list.

Each chapter ends with **What Python forced here**: what the translation had to decide, what the package does not compute and what did not translate. The [decision record](../../python-framework/DECISIONS.md) collects them.

## Three ways to read

- **Review the design in four stops.** [The growing filament](01-filament.md), [a third contributor](17-composition.md), [the same pump written two ways](time.md), [the authoring reference](authoring.md).
- **Bring a biological finding.** Begin with [molecular forms](02-forms.md). Follow its [identity](03-references.md), decide what is [available](05-assemblies.md) and supply a [law](07-functions.md). Then challenge the result with a [new observation](15-observations.md).
- **Question the foundation.** Start with [the alternatives](18-foundations.md). Check which answers survive a [change of representation](04-populations.md) and what an author can do without a [single update order](20-runtime.md).


## Start here

01 · [Can this filament still grow?](01-filament.md) — Work through two cellular contributions in one run.


## Molecules and assemblies

02 · [Molecular forms and evidence](02-forms.md) — Decide which claim applies to which copy.

03 · [Changing references](03-references.md) — Follow a residue, a position or a new encounter.

04 · [Populations and individuals](04-populations.md) — Decide when a smaller representation preserves the answer.

05 · [Assemblies and access](05-assemblies.md) — Separate the inventory, reservations and completed assembly.


## Behavior and resources

06 · [Chemistry and change](06-changes.md) — Distinguish a balance, an allowed transition and a law.

07 · [Functions and regulation](07-functions.md) — Supply parameters, response curves, memory and controls.

08 · [Jobs and their products](08-products.md) — Connect a particular polymerase to its own message.

09 · [Choices and histories](09-histories.md) — Express common causes, competing attempts and conditional waits.

10 · [Shared resources](10-sharing.md) — Turn local requests into joint grants and credits.


## The cell in space

11 · [Space and transport](11-space.md) — Keep the two ends of a crossing together.

12 · [Changing structures](12-structure.md) — Represent a join, an opening or the loss of an address.

13 · [Charge and voltage](13-physics.md) — Account for one pump cycle in three descriptions.

14 · [Frames and forces](14-motion.md) — Distinguish a moving sensor from a moving cargo.


## Observation and continuity

15 · [Observation and initialization](15-observations.md) — Choose coverage, history, denominators and admissible starting states.

16 · [Division and inheritance](16-inheritance.md) — Let a job outlive its parent cell.


## Putting it together

17 · [A third contributor](17-composition.md) — Give the filament a marker and expose a simultaneous conflict.

18 · [Two ways to write behavior](time.md) — Compare transfers and differential equations for one calcium balance.

19 · [Mathematical foundations](18-foundations.md) — Replace a clock, distinguish sampled control and continuous response.


## Reference

20 · [Authoring reference](authoring.md) — Look up declarations, units, replacement rules and a complete run.

21 · [Time and resolution of claims](20-runtime.md) — Check ordering, dependencies, restarts and diagnostics.


## Evidence and limits

These three chapters have no notation, so they were not copied. The links go to the second edition.

22 · [Breadth of the model](../second-edition/21-coverage.md) — Revisit all 49 biological subjects and see what remains unsupported.

23 · [What the corrections taught us](../second-edition/22-revisions.md) — Trace all 18 original returns through their independent rechecks.

24 · [Evidence and limits](../second-edition/evidence.md) — See what was reviewed, what changed and which decisions remain open.

## Where the examples come from

For a closer look, browse [123 design questions](../second-edition/explore.html?status=question) drawn from every completed pair of readings after block 70. The reader also groups them by chapter. Each question is the second edition's suggestion for applying the chapter to the two readings. The [earlier 140 pairs](../parallel/rounds/R03/synthesis-070/pairs.md) retain their original comparisons.

The [evidence index](../second-edition/explore.html) puts the reviewed molecular readings together by subject, with a separate entry for every assigned perspective that has a judgment. The [decision record](../second-edition/evidence.md) explains how earlier surveys, timing comparisons, first-draft corrections and unfinished work shaped the second edition. Interface proposals are open to replacement.
