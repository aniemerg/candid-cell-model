# Three contributors, one changing filament

*Third edition. [Second edition of this page](../second-edition/17-composition.md). The Python comes from [`examples/ch17_marker`](../../python-framework/examples/ch17_marker/).*

The [opening example](01-filament.md) gives the skeleton and exchange authors enough information to work together. Now invite someone who has read only their public declarations. They want a marker to attach when an uncapped filament first becomes large enough. Can they write their contribution without editing either existing component?

This is a new editorial exercise built from the example. The marker, times, and all extra rules are fictional. The exercise tests the proposal on paper. Independent authors have yet to attempt this combination.

## What each author gets to see

| Provider | Publishes | Keeps local |
| --- | --- | --- |
| Skeleton | End E of F, `E.capped` and when it changes | Spectrin and adducin identities, binding time, pending cap |
| Exchange | `F.amount` in U, its evolution between changes, and accepted transfers | Its choice of addition and loss functions |
| Marker | Its one holder and a history of accepted attachments | The qualification threshold |

The exchange author must grant access to the changing amount. Publishing only two reports of F would not support a first-crossing question. The marker reader need not know why capping happens.

```python
class Marker(Component):
    source = "Chapter 17. The marker, its threshold and its rules are fictional."

    marker: Subject = role("marker")
    end: Subject = role("fast-growing end", follows=Follows.POSITION)
    capped: PublishedFlag = reads_flag()
    size: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)

    holder = published(choice(on=marker, one_of=(nothing, end)))  # free, or on this end
    threshold = parameter(5.5 * U)

    attach = event(
        when=holder.is_(nothing) & (size >= threshold) & ~capped,  # the first time all are true
        sets=[holder.to(end)],
        record_time=True,
        publish_history=True,
    )

    terms = no_effect_on(
        capped,
        size,
        supply,
        text="The marker does not affect exchange or capping. A later cap does not displace it.",
    )
    retention = open_question(
        "If the filament disappears, is the marker retained or released?", about=[holder]
    )
```

The marker author adds one subject and wires the ports to what the others publish. Neither earlier file changes.

```python
added = Cell("marker_subjects", source="The marker author's own subject.")
M = added.subject("M", "marker")

marker = Marker(marker=M, end=E, capped=skeleton.capped, size=actin_in_F, supply=actin_in_L)

model = compose(patch, skeleton, exchange, added, marker)
```

The type checker reads that wiring. Passing the skeleton's private `bound` where `capped` is expected is an error before anything runs.

In the first start spectrin is separate. In the edit it starts associated. The two earlier authors’ laws remain unchanged.

## Work through the join

| Time T | First start | Edited start |
| --- | --- | --- |
| 0 | F = 4, end free, adducin available | F = 4, end free, adducin binds |
| 1 | F = 5, adducin binds, end free | F = 5, end becomes capped |
| 1½ | F = 5½, marker attaches | F = 5, marker remains free |
| 2 | F = 6, cap closes, marker stays attached | F = 5, end remains capped |
| 3 | F = 6, one attachment in the record | F = 5, no attachment |

The threshold time follows from the net free-end rate of 1 U/T. Sampling only at 1 and 3 misses the entire interval when both the size and access tests hold. An extra report at 1½ can reveal the attachment. It cannot create that opportunity.

## Make the authors disagree on purpose

For a separate comparison set the threshold to 6. In the first start it is reached exactly when the cap is due. The marker requires a free end at attachment. Capping changes that very condition. Two policies are plausible here.

- **Cap first.** Close the end, recheck eligibility, leave the marker free.
- **Admit the marker first.** Let it attach to the end that was free up to the boundary, then close the cap. Its contract lets an attached marker remain.

Both histories finish with the same amount and the same cap. If no joint rule settles the read of access against the write to access, report both possible marker states or stop that part of the calculation. The order in which the files were loaded is irrelevant. Merely detecting two writes to the same field would miss this conflict. The marker writes its holder while the skeleton writes the cap.

Composing the three contributions reports the question without running anything. It appears at any threshold, because the check sees a read and a write of the same fact by different authors. Whether they ever coincide needs execution.

```text
open          unsettled-order
question      Does marker.attach act if skeleton.cap comes due at the same instant?
because       marker.attach needs E.capped to be false. skeleton.cap sets it to true.
needed        A priority between the two events, or a statement that both outcomes are kept.
still known   A.bound, E.capped, F.actin, L.actin, S.partner
```

The run file is where both events are visible, so the joint rule lives there. An author picks a policy or keeps both outcomes on purpose.

```python
tie = first_start.with_parameters({marker.threshold: 6 * U}, label="threshold 6 U")
cap_first = tie.with_rules(first(skeleton.cap, then=marker.attach))
marker_first = tie.with_rules(first(marker.attach, then=skeleton.cap))
both_kept = tie.with_rules(either_order(skeleton.cap, marker.attach))
```

## Replace one law

Return the threshold to 5½. Suppose exchange now adds and removes one unit per T until capping. Every earlier rule still type-checks, but the amount stays four. No marker attaches in either history. The gross exchange reader still distinguishes one T of turnover from two.

Now replace the detailed exchange page with a declaration of final F only. The terminal inventory question may remain answerable. The marker author’s threshold question is unsupported unless a trajectory or a sufficient crossing rule accompanies that declaration. The framework should identify **which subscriber lost which answer** when an author makes such a replacement.

```python
equal_rates = first_start.with_parameters(
    {exchange.addition: 1 * U / T, exchange.loss: 1 * U / T},
    label="both rates 1 U/T",
    expectations=expected.EQUAL_RATES,
)
```

```python
final_amount_only = first_start.with_model(
    model.replacing("exchange", FinalAmount(filament=actin_in_F).named("final_amount")),
    label="exchange replaced by its final amount",
)
```

Comparing the run before and after the replacement gives this.

```text
error         unbound-name
question      What does the observation exchange.add.total refer to?
because       No contribution declares it.
needed        A declared name.

error         unbound-name
question      What does the observation exchange.remove.total refer to?
because       No contribution declares it.
needed        A declared name.

unsupported   lost-answer
question      What is F.actin at 1 T?
because       It is supplied only at 3 T.
needed        A trajectory for F.actin, or a value at 1 T.
still known   F.actin at 3 T

unsupported   lost-answer
question      When does marker.attach act?
because       marker.attach reads F.actin at every instant. final_amount supplies it only at 3 T.
needed        A trajectory for F.actin, or a rule sufficient to locate the change.
still known   F.actin at 3 T
```

## The handoff I would ask a contributor to write

> I read this end’s access and this filament’s amount continuously. I own one marker. I change only its holder. I need to know whether access is evaluated before or after a simultaneous closure. After attachment I no longer require access. If the filament itself disappears, a retention or release rule is still needed.

This short paragraph exposes the only additional agreements the marker needs in this example. The simulator should be able to check them from the structured declarations. Three of them are checked now. The ports say what the marker reads. `no_effect_on` is verified when the model is composed. The retention question is recorded with `open_question`. The question about a simultaneous closure is reported only once the skeleton is composed beside the marker.

## What Python forced here

- **Threshold.** The edition writes it as an `input` in the component and as a `parameter` in the run. Here it is a parameter with a declared value that the run may override. [I3](../../python-framework/DECISIONS.md#inconsistencies-found-in-the-second-edition)
- **“Initially free”.** The marker's starting value moved to the run, with every other starting fact. [I4](../../python-framework/DECISIONS.md#inconsistencies-found-in-the-second-edition)
- **Only a preventing write needs a joint rule.** Association enables binding at the same instant and needs none. The cap prevents attachment, so the order matters. [D12](../../python-framework/DECISIONS.md#decisions)
- **A promise needs a port.** To promise no effect on the local pool, the marker declares a `supply` port it never reads. [G10](../../python-framework/DECISIONS.md#what-did-not-translate)
- **A reader cannot yet state the order question itself.** It appears only after a writer is composed. [P1](../../python-framework/DECISIONS.md#proposals)

<!-- guide navigation -->

---

[← Division and inheritance](16-inheritance.md) · [Contents](README.md) · [Two ways to write behavior →](time.md)
