# Calls made while building the first implementation

[The implementation](README.md) · [What it computes](RESULTS.md) · [The specification](../interface-synthesis/third-edition/20-runtime.md) · [Stage 2's decisions and gaps](../python-framework/DECISIONS.md)

The request was to build a first implementation of the framework from the third edition, to make any needed calls and to record them. This page is the record. A call is a choice the edition did not make for me. Each entry says what was chosen, why, and which test holds it in place. The work has a single author, and no entry here has been reviewed by anyone else.

Three calls deserve a second opinion before anything is built on them: [C12 and C13](#at-an-instant) on what counts as a conflict at one instant and what happens with no rule, [C18](#what-nobody-decided) on carrying an unknown forward and never choosing a default, and [C8](#time) on how the engine decides what holds just after an instant.

## Scope and layout

**C1 · The request means an engine.** The third edition's package already checks descriptions. What it lacks is everything in chapter 21, and gap G21 says every table over time is a hand calculation. I read "a first implementation of the framework" as the engine chapter 21 specifies, with every table over time in the edition as its acceptance test. The Stage 2 brief said to stop before building a simulation engine. The new request replaces that line.

**C2 · A new folder holding a copy that is extended.** `first-implementation/` starts from a copy of `python-framework/src/cellmodel` and keeps the package name `cellmodel`, at version 0.2.0. The edition's example files import `cellmodel`, so they run on the new package without an edit. `python-framework/` is not changed. It remains the record of Stage 2, and its statement that nothing advances time is still true of it.

**C3 · The examples are read where they are.** `runs/` and the tests import `python-framework/examples`. Nothing is copied. The files that build the edition's pages are the files the engine executes, so the two cannot drift apart. The cost is that this folder does not stand alone.

**C4 · Only the chosen shape is kept.** Stage 1 compared three ways to write a component and the user chose typed classes. `shapes/classes.py` became `components.py`. The other two shapes are not carried over. Three Stage 2 test files compare the shapes and so cannot run here. The four that test the core and the chapters do run, unchanged.

**C5 · A branch, and no push.** The work is committed on a new branch, `first-implementation`. The Stage 1 and Stage 2 work was uncommitted when this began, so it was committed first as a baseline. Nothing has been pushed and no pull request was opened.

**C6 · The edition's pages are not edited.** Several pages say a table is a hand calculation or that no engine exists. Those sentences are true of the package the edition describes. The computed values are in [RESULTS.md](RESULTS.md). Whether the edition should now say more is a decision about the edition.

## Time

**C7 · Time is an exact fraction in the run's own unit.** A run has one time unit, the unit of its horizon. A rate, a wait or a signal written in another time unit is refused with a `time-unit` finding. Nothing is converted. `time_unit("ms")` registers a further unit. *Test: the tank written in seconds and in milliseconds gives the same physical times.*

**C8 · What holds just after an instant is found by looking a very short way ahead.** At a boundary a comparison can sit exactly on its edge. The engine evaluates the laws at the current values moved along their current direction by one part in 2⁶⁴ of the horizon, and repeats until the rates and the direction they produce agree. If they cannot agree, the boundary has no consistent continuation and that is reported ([C19](#what-nobody-decided)). The alternative was a rule for each kind of comparison, which would not cover a condition inside a rate.

**C9 · Equality qualifies, and a strict comparison acts at the boundary.** `level >= 3 U` first holds at the instant the level is 3 U. `level > 3 U` has no first instant. Its event acts at the instant the level is 3 U and rising, after everything else at that instant has settled. Chapter 21 asks the author to say whether equality qualifies. The operator the author writes is that statement. *Test: both forms act at 3 T on a rising tank.*

**C10 · A supplied change applies from its stated time.** A signal that changes at 1 s has its new value in the settled state at 1 s. `before=True` gives the earlier side. Chapter 21 allows exceptions to this default, and the notation has no way to write one.

**C11 · A law's stopping condition ends it for good.** `law(..., until=condition)` stops at the first instant the condition holds and does not restart if the condition later lapses. *Test: the cargo that reaches a receding receiver stays where they met.*

## At an instant

**C12 · What counts as a conflict.** Two events due at one instant conflict when the effects of one make the condition of the other false while it held before, or when they set one fact to different values. A write that enables another event is no conflict. The enabled event is reconsidered at the same instant. This is the reading of chapter 21's "changed eligibility" that Stage 2's static check already used.

**C13 · No rule means every admissible order is kept.** With a priority rule the later event is deferred and judged again after the first has acted. With `either_order` each order becomes its own history and the result is `alternatives kept`. With no rule the same histories are kept and the result is `open`, with an `unsettled-order` finding that carries the time and the values still known. No order is taken from names, from the order files were loaded, or from chance. The histories carry no weights, because the edition gives none. *Test: the tie at 6 U, forwards and backwards.*

**C14 · A threshold inside a Python function is not searched for.** The engine locates the zero of every comparison written as a condition. A rate body written with `@function` is opaque. Its `if` is honoured whenever the rate is evaluated, and the instant it flips is found only when a published comparison or the stock's own floor marks it. The calcium pump of chapter 18 tests for an empty source inside such a function. Its boundary is still found, because the floor of the stock it draws on is always watched.

**C15 · An event that may repeat is renewed when its condition lapses.** With `once=False` an event acts once each time its condition goes from false to true. Chapter 21 asks what renews a spent opportunity. The notation has no place to say, so this is the smallest rule that ends a chain of immediate actions. *Test: a notice that fires at 1 T and at 3 T.*

**C16 · A wait is judged on settled states.** A wait earns time while its condition holds just after each instant. A flicker inside one instant does not interrupt it. It completes only if the condition also holds at the completing instant. `RESET` returns its progress to zero, `PAUSE` keeps it, and `CANCEL` spends the event and records a cancelled occurrence. *Tests: one wait, interrupted from 1 T to 1½ T, under each policy.*

**C17 · A missing age is not zero.** A wait whose condition already holds at the start needs its age, from `elapsed=` or from `waits_start_at_zero=True`. Without one the event is undecided from the start and what it sets is unknown. The engine does not enumerate the possible ages. That would turn one missing number into a family of histories, which is a larger answer than a first implementation should give without being asked.

## What nobody decided

**C18 · An unknown is carried forward, and no default is chosen.** When a decision or an input is missing, the values that depend on it become `Unknown` from that time, with the reason and what is needed. Whatever reads them becomes unknown too. Everything else is still computed. The cases are: an unshared stock, two controls on one rate, a starting value that is unknown or supplied only at a later time, a wait with no age, an event whose condition reads an unknown, balances that conflict or are not linear, and an empty source with no rule. Chapter 21 says to carry a missing dependency forward and never to fabricate the missing choice.

**C19 · A boundary with no consistent continuation is reported.** Chapter 18 says a check at the instant of contact does not guarantee a unique continuation. Start the calcium pump with one unit in the cytoplasm. It empties at 2 ln 2. Empty, the pump requests nothing and the return path refills it. Refilled, the pump empties it again. The engine reports `no-continuation` at that time and names both rules. It does not invent a balancing rate. An author can supply one. *Test: the edition's pump, and the same pump with its rule published as a condition.*

**C20 · A stock that a flow draws on has a floor at zero.** The engine watches for it without being told. If a rate still draws on an empty stock and no rate states a rule for that, the finding is `overdrawn-stock` and nothing is taken below zero. The third edition's filament avoids this only because its rates carry their own conditions.

**C21 · A priority policy says nothing about claimants it does not rank.** Ranked claimants are served in order. Unranked ones come after. If two or more unranked claimants together want more than remains, the shortfall between them is left open as `unranked-claimants`. An earlier draft served them in name order, which was an invented decision. *Test: three claimants, one ranked.*

**C22 · An event that reads a lost value is undecided from that instant.** What it sets becomes unknown at the same time as the value it reads. An earlier draft noticed only at the next boundary, which left a stale known value in between.

**C23 · A description with an error is refused.** `execute()` raises `ExecutionRefused` with the findings. The one exception is an observation that names nothing declared. That is answered `Inapplicable`, and the rest of the run proceeds. A run with no clock raises `ExecutionUnavailable`, because there is nothing to advance.

## Numbers

**C24 · Exact where possible, numerical where necessary, and labelled.** If no rate in force reads an amount that is moving, the stretch is linear and is advanced in exact fractions. Otherwise the amounts involved are integrated with an adaptive Dormand–Prince method of order five, to a relative tolerance of 1e-9 by default. The integrator is sixty lines in `numeric.py`, so the package has no dependencies. An integrated value is `Approximate` and names its method. *Tests: chapter 18 against its closed form to 1e-8.*

**C25 · A comparison that changes inside a numerical step is approached, not crossed.** Every comparison is evaluated at every point the method tries. If one differs, the step is halved, down to 1e-13 of the stretch, and only a step that short may cross. A rate that jumps at the boundary is therefore never integrated across. A stock that reaches its own floor is recorded as exactly zero.

**C26 · After a numerically located boundary, every later value in that history is approximate.** The time of the boundary is approximate, and the engine does not trace which later values depend on it. Labelling all of them is conservative. A value that is in fact exact may be marked approximate. The reverse cannot happen.

**C27 · A sampled response holds every rate.** `run.sensed(every=p)` senses flows, cycles and laws at multiples of `p` from time zero and holds them between. Events still act when their conditions first hold, and a threshold between two sensing instants is still located. The edition's examples need exactly this. A component that senses on its own schedule while others respond continuously has no notation yet.

**C28 · The left-edge method reuses the same machinery.** `solved_by(left_edge(h))` holds every rate over steps of `h`, and every value is labelled approximate. When a run has both a sensing schedule and a numerical step, the schedule decides when rates are refreshed. Chapter 21's check asks for exactly that. *Test: five step sizes, one sensing schedule, one answer.*

**C29 · A fraction that has outgrown its use is rounded.** Held rates that pass through a ratio can double their digits at every sample. Past 512 bits a held rate is rounded to sixteen digits and the answer is labelled approximate. Under a numerical step, held rates are always rounded.

**C30 · An effort limit is reported as a limit.** The limits are 200 passes at one instant, 100,000 changes in one history and 200,000 numerical steps in one stretch. Reaching one gives an `effort-limit` finding that says the limit alone proves neither an endless chain nor a stable state, as chapter 21 requires. Forty changes in a row, each closer than a billionth of the horizon, are reported separately as `accumulating-changes`.

## Results

**C31 · A result keeps the whole history.** Every stretch is retained, so any time in the run can be asked about afterwards, on either side of an instant. A question never changes the history. *Test: twenty-five extra reports change no action and no balance.*

**C32 · Three statuses.** `settled` means one history and no finding. `alternatives kept` means several histories that an author asked for. `open` means a finding. An open result still answers everything that does not depend on the finding.

**C33 · Histories are merged where they agree.** With several histories a question returns one answer if they all give it, and `Alternatives` otherwise, each outcome labelled with the choices that lead to it.

**C34 · Every transfer is recorded whether or not the author published it.** Each flow has a running total, each cycle an extent and each law an accrued amount. `transfers`, `unaccounted` and `charge_crossed` are computed from these. Reading them moves nothing. *Test: a second reader leaves one debit and one credit.*

**C35 · A finding can carry a time.** `Diagnostic` gained an optional `at`. It is printed only when present, so the sixteen blocks the edition prints are unchanged.

**C36 · A saved state is the end of a result.** It holds the time, every value, what is unknown and why, each wait's progress, held rates and so the phase of sensing, which events are spent, which laws have ended, the occurrences so far and the choices already made. It is written as JSON with exact fractions. A description that does not declare the same facts refuses it. A resumed result covers only what it ran.

## The results page

**C37 · When a computed value agrees with a paper value.** An exact answer must equal the paper value, or round to it at the precision the edition prints. An approximate answer must round to it at that precision, or lie within one part in a million when the edition prints no decimals. A test checks that each paper value appears on the page it is cited from, and that a wrong paper value would be caught.

**C38 · Chapter 14's moving receiver is written here.** The edition gives that variation in two sentences and no file. `runs/moving_receiver.py` writes it as a component so the engine can be asked. It is the one model in `runs/` that the edition does not supply.

**C39 · Seven open runs are listed with their findings.** Four are the edition's own. Three are variations I chose because the edition's prose describes them: the calcium pump started near empty, the pump chapter run for a third second, and the tie with both orders kept.

## What these calls leave open

- The engine has had no reader but its author. An independent review was run before this page was finished, and what it found is recorded in the commit history.
- No call here has been tested against a model the edition did not write, apart from the small invented ones in the tests.
- Chance over time, voltage, non-linear relations and the record chapters are not implemented. [The README lists them](README.md#what-is-not-implemented).
