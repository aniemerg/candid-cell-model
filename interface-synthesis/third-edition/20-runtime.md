# How to interpret a contribution

*Third edition. [Second edition of this page](../second-edition/20-runtime.md). The Python comes from [`examples/ch17_marker`](../../python-framework/examples/ch17_marker/).*

An author writes a wait of two seconds. A colleague writes a continuous supply. At exactly two seconds a third contribution withdraws something the waiting job needs. Is there a result? This page specifies the proposed default for a run that combines continuous change and discrete occurrences. Other mathematical accounts must say which of these promises they make.

## Before time starts

1. Choose cell instances, the physical boundary, the included processes, external supplies, starting constraints, time origin and requested outputs. Identify observations of one history separately from comparisons across histories.
2. Bind each name to a subject, property, place, unit and authority. Distinguish requests, granted rates, amounts already completed and observations. Require an explicit mapping when two contributors use different representations.
3. Check domains, initial identities, completeness claims and shared obligations. A part may count through two views while having one physical holder. A waiting job needs a subject and any progress earned before opening.
4. Test simultaneous relationships together. A missing law can leave a partial query useful. If an active calculation depends on the missing law, carry the dependency forward. Never insert a one-step lag merely to make a circular dependency disappear.
5. Resolve initial actions at the origin. Distinguish the supplied state just before opening from the first settled report. An initially marked site can enable recognition without a new marking event.

## Between two observations

Find the next externally supplied change, requested physical sample, scheduled action, first qualifying threshold, completed wait, depletion, local stop or horizon. A continuous solver may have to locate that boundary while solving. A report within an interval may evaluate the solution there. It confers no opportunity to act.

Credit all work earned on the interval up to the boundary exactly once. For a held rate, multiply by elapsed time. For a continuous law use the accumulated solution. For a supplied interval total use it once for that interval. To split such a total, require a profile, a declared splitting convention or bounds.

## At the boundary

| Order | Framework responsibility | What the author must specify |
| --- | --- | --- |
| 1 | Finish the preceding continuous work and install due external inputs | Which side of a signal change applies, including exceptions to the default |
| 2 | Collect due claims on the same state. Recheck subject, presence, access, capacity and eligibility. | What the wait held, what interruption means and whether equality qualifies |
| 3 | Resolve incompatible use, write conflicts and changed eligibility together | A priority, a joint update, weights or explicitly open alternatives |
| 4 | Apply accepted effects together once. Preserve unaffected facts. | New holders, references, released material and the fate of losing claims |
| 5 | Reconsider newly enabled actions at this time | What renews a spent opportunity and why immediate reactions end |
| 6 | Publish the settled state and active laws, then report | Whether a reader instead needs the earlier side or a particular occurrence |

A rejected group must leave no partial withdrawal or phantom credit. An action requiring a partner cannot be considered independent of the partner’s removal just because it writes a different field. The [marker at capping](17-composition.md) shows the ambiguity. For a family of answers retain alternative settlements where supported. A required unique trajectory remains blocked until a choice is supplied.

A sequence with no stable state at an instant needs a diagnostic. So does an infinite succession of strictly later events accumulating before the requested horizon. Reaching a computational effort limit alone proves neither. Give the last established time, participating rules and the unresolved question.

## A repeatable check of a saved state

Save persistent values, identities and ownership, any carried parameters, the phase of physical sampling, pending work and its rights, shared decisions, relevant history, and which actions have already settled at the checkpoint. A compressed representation is allowed if it supports the declared continuation and observation questions.

| Change only this | Expected check |
| --- | --- |
| Add reports before and after a threshold | Same actions and physical balances |
| Express seconds in milliseconds | Same physical times after rescaling delays, coefficients and rates |
| Rename or reorder independent contributors | Same results, including weights of alternatives |
| Add a second reader for one transfer | One debit and one credit on that transfer |
| Restart immediately after completion | No replay of the completed work |
| Refine the numerical step of a held controller | Same physical sampling instants |
| Replace a trajectory with its endpoint | Detect any unsupported intermediate request |
| Withdraw completeness of an inventory | Former exact exclusions can become unknown |
| Split one description of an outcome into synonyms | Same probability of the physical outcome |

For a replay of a chosen trajectory, match the realized choices. For a distributional comparison, match the conditional law and dependencies. For a set-valued result, compare the possible answers and which combinations can coexist. These are different success criteria.

## What a useful failure looks like

```text
open          unsettled-order
question      Does marker.attach act if skeleton.cap comes due at the same instant?
because       marker.attach needs E.capped to be false. skeleton.cap sets it to true.
needed        A priority between the two events, or a statement that both outcomes are kept.
still known   A.bound, E.capped, F.actin, L.actin, S.partner
```

That is what the package prints for the [marker at capping](17-composition.md) before any time has run. The question, the conflict, what is needed and what is still known all come from the declarations. The second edition's block also gave a time, 2 T, and a known line, “F reached 6 U and capping is due on E”. Both need an engine. Only execution finds whether and when the two come due together. `still known` lists facts by name. Their values at 2 T also need execution.

The last line is justified because the example explicitly rules out feedback from the marker. Remove that promise and the uncertainty may also reach exchange. Explain the affected dependency rather than discarding the whole cell or silently fabricating the missing choice.

## What Python forced here

- **This page specifies an engine.** None exists. `Run.execute()` raises `ExecutionUnavailable` and names what an engine would need.
- **Part of “Before time starts” is checked now.** Names bind to declared subjects and facts. Units agree at every connection. Every fact has a starting value or a stated reason it is unknown. Linear relations are tested together. An event whose condition another author's event can defeat at the same instant is reported.
- **A failure is a record.** `Diagnostic` has a code, a severity, a question, a reason and what is needed. The text block is its `render()`.
- **Not translated.** Everything between two observations and at the boundary, and the table of repeatable checks of a saved state. [G31](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Authoring reference](authoring.md) · [Contents](README.md) · [Breadth of the model →](../second-edition/21-coverage.md)
