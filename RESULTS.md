# What the engine computes

Written by `uv run python -m runs.tables`. A test fails when this page is out of date.

The third edition worked every table with a time column on paper. Its package checks a description and does not advance time. This page executes the edition's own example files on the engine in this folder and puts each computed value beside the paper value. **139 of 139 values agree.**

A value marked *about* was integrated numerically or located by a numerical search. Every other computed value is an exact fraction. A paper value is written as the edition prints it.

## Chapter 1

### Two cells with the same inventory at time 1

[The chapter](../interface-synthesis/third-edition/01-filament.md). `cells.cell_1` and `cells.cell_2`, continuous response, from 0 to 3 T.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Separate, read at 1: capped | No | false | agrees |
| Separate, read at 1: added | 2 | 2 U | agrees |
| Separate, read at 1: removed | 1 | 1 U | agrees |
| Separate, read at 1: filament | 5 | 5 U | agrees |
| Separate, read at 1: local pool | 3 | 3 U | agrees |
| Associated, read at 1: capped | Yes | true | agrees |
| Associated, read at 1: added | 2 | 2 U | agrees |
| Associated, read at 1: removed | 1 | 1 U | agrees |
| Associated, read at 1: filament | 5 | 5 U | agrees |
| Associated, read at 1: local pool | 3 | 3 U | agrees |
| Separate, read at 3: capped | Yes | true | agrees |
| Separate, read at 3: added | 4 | 4 U | agrees |
| Separate, read at 3: removed | 2 | 2 U | agrees |
| Separate, read at 3: filament | 6 | 6 U | agrees |
| Separate, read at 3: local pool | 2 | 2 U | agrees |
| Associated, read at 3: capped | Yes | true | agrees |
| Associated, read at 3: added | 2 | 2 U | agrees |
| Associated, read at 3: removed | 1 | 1 U | agrees |
| Associated, read at 3: filament | 5 | 5 U | agrees |
| Associated, read at 3: local pool | 3 | 3 U | agrees |

### A report at 1½

[The chapter](../interface-synthesis/third-edition/01-filament.md). The same two runs, asked at a time neither author scheduled. No rate was refreshed by asking.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Separate: filament at 1½ | 5½ | 5.5 U | agrees |
| Associated: filament at 1½ | 5 | 5 U | agrees |

## Chapter 7

### One control, two possible targets

[The chapter](../interface-synthesis/third-edition/07-functions.md). `rna.no_control`, `scale_production` and `scale_removal`, with every rate sensed once per second and held.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| No control: made from 1 to 2 s | 2 | 2 amol | agrees |
| No control: removed from 1 to 2 s | 1.25 | 1.25 amol | agrees |
| No control: final R | 5.75 | 5.75 amol | agrees |
| Scale production: made from 1 to 2 s | 0.5 | 0.5 amol | agrees |
| Scale production: removed from 1 to 2 s | 1.25 | 1.25 amol | agrees |
| Scale production: final R | 4.25 | 4.25 amol | agrees |
| Scale removal: made from 1 to 2 s | 2 | 2 amol | agrees |
| Scale removal: removed from 1 to 2 s | 0.3125 | 0.3125 amol | agrees |
| Scale removal: final R | 6.6875 | 6.6875 amol | agrees |

## Chapter 9

### Captured probability at time 1

[The chapter](../interface-synthesis/third-edition/09-histories.md). `rates.one_receptor` and `rates.two_receptors`. The laws read amounts that move, so they are integrated numerically.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| One receptor: captured at 1 | 0.264 | about 0.264241 | agrees |
| Two receptors: captured at 1 | 0.400 | about 0.399576 | agrees |

## Chapter 10

### Two claimants on one stock

[The chapter](../interface-synthesis/third-edition/10-sharing.md). `run.four_proportional`, `two_proportional` and `four_priority`, continuous response, from 0 to 3 T.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Four, proportional: first work at 1 | 4/3 | 4/3 U | agrees |
| Four, proportional: second work at 1 | 2/3 | 2/3 U | agrees |
| Four, proportional: stock at 1 | 2 | 2 U | agrees |
| Four, proportional: first work at 3 | 8/3 | 8/3 U | agrees |
| Four, proportional: second work at 3 | 4/3 | 4/3 U | agrees |
| Four, proportional: first empty | 2 | 2 T | agrees |
| Two, proportional: first work at 1 | 4/3 | 4/3 U | agrees |
| Two, proportional: second work at 1 | 2/3 | 2/3 U | agrees |
| Two, proportional: stock at 1 | 0 | 0 U | agrees |
| Two, proportional: first work at 3 | 4/3 | 4/3 U | agrees |
| Two, proportional: second work at 3 | 2/3 | 2/3 U | agrees |
| Two, proportional: first empty | 1 | 1 T | agrees |
| Four, first claimant has priority: first work at 1 | 2 | 2 U | agrees |
| Four, first claimant has priority: second work at 1 | 0 | 0 U | agrees |
| Four, first claimant has priority: stock at 1 | 2 | 2 U | agrees |
| Four, first claimant has priority: first work at 3 | 4 | 4 U | agrees |
| Four, first claimant has priority: second work at 3 | 0 | 0 U | agrees |
| Four, first claimant has priority: first empty | 2 | 2 T | agrees |

## Chapter 13

### One cycle, three readers

[The chapter](../interface-synthesis/third-edition/13-physics.md). `run.two_seconds`, with every rate sensed once per second and held.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| 0–1 s: X | 4 | 4 amol | agrees |
| 0–1 s: Y | 2 | 2 amol | agrees |
| 0–1 s: ATP left | 4 | 4 amol | agrees |
| 0–1 s: Na⁺ inside | 20 | 20 amol | agrees |
| 0–1 s: K⁺ inside | 68 | 68 amol | agrees |
| 0–1 s: net charge amount out | 2 | 2 amol | agrees |
| 1–2 s: X | 3 | 3 amol | agrees |
| 1–2 s: Y | 2 | 2 amol | agrees |
| 1–2 s: ATP left | 1 | 1 amol | agrees |
| 1–2 s: Na⁺ inside | 13 | 13 amol | agrees |
| 1–2 s: K⁺ inside | 74 | 74 amol | agrees |
| 1–2 s: net charge amount out | 1 | 1 amol | agrees |

### The same chapter in prose

[The chapter](../interface-synthesis/third-edition/13-physics.md). The same run, and `run.no_capacity` for the last two rows.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| ADP gained over both intervals | seven | 7 amol | agrees |
| Phosphate gained over both intervals | seven | 7 amol | agrees |
| Proton product gained over both intervals | seven | 7 amol | agrees |
| Water at 2 s | 93 | 93 amol | agrees |
| Capacity zero: ATP at 1 s | eight | 8 amol | agrees |
| Capacity zero: sodium inside at 1 s | 32 | 32 amol | agrees |

## Chapter 14

### Change only the load

[The chapter](../interface-synthesis/third-edition/14-motion.md). `run.light_load` and `run.heavy_load`. The speed is recovered from the force balance, and the arrival is located on the law.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Load 1: speed | 2 | 2 L/T | agrees |
| Load 1: the receiver acquires the object at | 2 | 2 T | agrees |
| Load 3: speed | 1 | 1 L/T | agrees |
| Load 3: transfer occurs at | 4 | 4 T | agrees |
| Load 1: holder at 3 | receiver | receiver | agrees |
| Load 3: holder at 3 | nothing | nothing | agrees |

### If the receiver also moves

[The chapter](../interface-synthesis/third-edition/14-motion.md). The edition gives this variation in prose only. `runs/moving_receiver.py` writes it as a component: the receiver starts at 4 L and moves away at 1 L/T.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Load 1: meets the cargo at | 4 | 4 T | agrees |
| Load 3: contact | never | never | agrees |
| Load 3: separation at 5 | 4 | 4 L | agrees |

## Chapter 17

### A third contributor joins

[The chapter](../interface-synthesis/third-edition/17-composition.md). `run.first_start` and `run.edited_start`, continuous response, from 0 to 3 T.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| First start: F at 0 | 4 | 4 U | agrees |
| Edited start: F at 0 | 4 | 4 U | agrees |
| First start: F at 1 | 5 | 5 U | agrees |
| Edited start: F at 1 | 5 | 5 U | agrees |
| First start: F at 1½ | 5½ | 5.5 U | agrees |
| Edited start: F at 1½ | 5 | 5 U | agrees |
| First start: F at 2 | 6 | 6 U | agrees |
| Edited start: F at 2 | 5 | 5 U | agrees |
| First start: F at 3 | 6 | 6 U | agrees |
| Edited start: F at 3 | 5 | 5 U | agrees |
| First start: marker attaches at | 1½ | 1.5 T | agrees |
| First start: cap closes at | 2 | 2 T | agrees |
| First start: holder at 3 | E | E | agrees |
| Edited start: end becomes capped at | 1 | 1 T | agrees |
| Edited start: attachments | never | never | agrees |
| Edited start: holder at 3 | nothing | nothing | agrees |

## Chapter 18

### One calcium balance, written as two transfers

[The chapter](../interface-synthesis/third-edition/time.md). `run.unphosphorylated` and `run.edited`.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Pump rate 1, time 1: pumped P | 1 | 1 U | agrees |
| Pump rate 1, time 1: returned R | 1 | 1 U | agrees |
| Pump rate 1, time 1: cytoplasm C | 8 | 8 U | agrees |
| Pump rate 1, time 1: reticulum S | 2 | 2 U | agrees |
| Pump rate 1, time 3: pumped P | 3 | 3 U | agrees |
| Pump rate 1, time 3: returned R | 3 | 3 U | agrees |
| Pump rate 1, time 3: cytoplasm C | 8 | 8 U | agrees |
| Pump rate 1, time 3: reticulum S | 2 | 2 U | agrees |
| Pump rate 2, time 1: pumped P | 2 | about 2.000000 U | agrees |
| Pump rate 2, time 1: returned R | 1.213 | about 1.213061 U | agrees |
| Pump rate 2, time 1: cytoplasm C | 7.213 | about 7.213061 U | agrees |
| Pump rate 2, time 1: reticulum S | 2.787 | about 2.786939 U | agrees |
| Pump rate 2, time 3: pumped P | 6 | about 6.000000 U | agrees |
| Pump rate 2, time 3: returned R | 4.446 | about 4.446260 U | agrees |
| Pump rate 2, time 3: cytoplasm C | 6.446 | about 6.446260 U | agrees |
| Pump rate 2, time 3: reticulum S | 3.554 | about 3.553740 U | agrees |

### The same balance, written as relations

[The chapter](../interface-synthesis/third-edition/time.md). `run.rate_one` and `run.rate_two`.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Pump rate 1, time 1: pumped P | 1 | 1 U | agrees |
| Pump rate 1, time 1: returned R | 1 | about 1.000000 U | agrees |
| Pump rate 1, time 1: cytoplasm C | 8 | about 8.000000 U | agrees |
| Pump rate 1, time 1: reticulum S | 2 | about 2.000000 U | agrees |
| Pump rate 1, time 3: pumped P | 3 | 3 U | agrees |
| Pump rate 1, time 3: returned R | 3 | about 3.000000 U | agrees |
| Pump rate 1, time 3: cytoplasm C | 8 | about 8.000000 U | agrees |
| Pump rate 1, time 3: reticulum S | 2 | about 2.000000 U | agrees |
| Pump rate 2, time 1: pumped P | 2 | 2 U | agrees |
| Pump rate 2, time 1: returned R | 1.213 | about 1.213061 U | agrees |
| Pump rate 2, time 1: cytoplasm C | 7.213 | about 7.213061 U | agrees |
| Pump rate 2, time 1: reticulum S | 2.787 | about 2.786939 U | agrees |
| Pump rate 2, time 3: pumped P | 6 | 6 U | agrees |
| Pump rate 2, time 3: returned R | 4.446 | about 4.446260 U | agrees |
| Pump rate 2, time 3: cytoplasm C | 6.446 | about 6.446260 U | agrees |
| Pump rate 2, time 3: reticulum S | 3.554 | about 3.553740 U | agrees |

## Chapter 19

### The pump responding continuously

[The chapter](../interface-synthesis/third-edition/18-foundations.md). `pump.two_seconds`, five laws over one interval, integrated numerically to a relative tolerance of 1e-9.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| ATP at 2 s | 1.85222 | about 1.8522221 amol | agrees |
| Sodium inside at 2 s | 15.55667 | about 15.5566662 amol | agrees |
| Sodium inside at 2 s, as the chapter opens | 15.557 | about 15.556666 amol | agrees |

### A step is a method. A sensing interval is biology.

[The chapter](../interface-synthesis/third-edition/18-foundations.md). `pump.two_seconds` with `solved_by(left_edge(step))`, and again with `sensed(every=1 * s)` as well.

| Value | Paper | Computed | |
| --- | ---: | ---: | --- |
| Step 1 s: fresh every step, Na inside at 2 | 13.000 | about 13.000000 amol | agrees |
| Step 1 s: sensed once per second | 13.000 | 13 amol | agrees |
| Step ½ s: fresh every step, Na inside at 2 | 14.393 | about 14.392879 amol | agrees |
| Step ½ s: sensed once per second | 13.000 | 13 amol | agrees |
| Step ¼ s: fresh every step, Na inside at 2 | 15.002 | about 15.001837 amol | agrees |
| Step ¼ s: sensed once per second | 13.000 | 13 amol | agrees |
| Step ⅛ s: fresh every step, Na inside at 2 | 15.286 | about 15.285504 amol | agrees |
| Step ⅛ s: sensed once per second | 13.000 | 13 amol | agrees |
| Step 1/256 s: fresh every step, Na inside at 2 | 15.548 | about 15.548371 amol | agrees |
| Step 1/256 s: sensed once per second | 13.000 | 13 amol | agrees |

## Runs the edition leaves open

For these runs the edition says a decision or a value is missing. The engine has to stop where the edition stops. It reports the first instant affected and keeps every answer that does not depend on the missing piece.

| Run | What is missing | Status | Finding | At | Kept |
| --- | --- | --- | --- | ---: | --- |
| ch07 `run.two_controls` | Two unrelated controls replace one rate. | open | unsettled-control | 0 s | one history |
| ch10 `run.no_policy` | Two claimants and no sharing policy. | open | unshared-stock | 0 T | one history |
| ch17 `run.tie` | The threshold is 6 U, so the marker and the cap come due together. | open | unsettled-order | 2 T | 2 histories |
| ch17 `run.both_kept` | The same tie, with both orders kept on purpose. | alternatives kept | none |  | 2 histories |
| ch17 `run.final_amount_only` | The exchange is replaced by its final amount. | open | depends-on-unknown | 0 T | one history |
| ch18 `run.edited`, C starts at 1 U | The cytoplasm empties. The chapter says a check at contact does not guarantee a unique continuation. | open | no-continuation | about 1.386294 T | one history |
| ch13 `run.two_seconds`, run to 3 s | Held for a third second, the rate would take ATP below zero. No rate states a rule for that. | open | overdrawn-stock | 17/6 s | one history |

## One of those findings in full

`uv run python -m runs examples.ch17_marker.run tie` prints this.

```text
run: threshold 6 U, from 0 T to 3 T
status: open
reading of time: continuous response, immediate settlement, settled state reported

history: marker.attach acts before skeleton.cap
occurrences
  1 T        skeleton.associate: S.partner = F
  1 T        skeleton.bind_adducin: A.bound = true
  2 T        marker.attach: M.holder = E
  2 T        skeleton.cap: E.capped = true

history: skeleton.cap acts before marker.attach
occurrences
  1 T        skeleton.associate: S.partner = F
  1 T        skeleton.bind_adducin: A.bound = true
  2 T        skeleton.cap: E.capped = true

observations
  at 1 T     F.actin = 5 U
  at 1 T     L.actin = 3 U
  at 1 T     E.capped = false
  at 1 T     M.holder = nothing
  at 3 T     F.actin = 6 U
  at 3 T     L.actin = 2 U
  at 3 T     E.capped = true
  at 3 T     M.holder = one of: E if marker.attach acts before skeleton.cap; nothing if skeleton.cap acts before marker.attach
  whole run  marker.attach.history = one of: (2 T) if marker.attach acts before skeleton.cap; never if skeleton.cap acts before marker.attach
  whole run  exchange.add.total = 4 U
  whole run  exchange.remove.total = 2 U

at the end, 3 T
  A.bound = true
  E.capped = true
  F.actin = 6 U
  L.actin = 2 U
  M.holder = one of: E if marker.attach acts before skeleton.cap; nothing if skeleton.cap acts before marker.attach
  S.partner = F
  exchange.add.total = 4 U
  exchange.remove.total = 2 U

open          unsettled-order
at            2 T
question      Does marker.attach act when skeleton.cap comes due at the same instant?
because       marker.attach needs E.capped to be false. skeleton.cap sets it to true.
needed        A priority between the two events, or a statement that both outcomes are kept.
still known   A.bound = true, E.capped = true, F.actin = 6 U, L.actin = 2 U, S.partner = F
```
