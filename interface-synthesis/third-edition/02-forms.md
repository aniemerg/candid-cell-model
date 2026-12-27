# Which protein did the author mean?

*Third edition. [Second edition of this page](../second-edition/02-forms.md). The Python comes from [`examples/ch02_forms`](../../python-framework/examples/ch02_forms/).*

You are adding a partner for a protein that binds tubulin. Searching the protein entry turns up both an affirmative and a negative annotation. Should the interaction be allowed in this cell?

Start with the [CDK5R1 reading](../parallel/rounds/R03/R03-C-196-Q15078/draft-02.md). Call the explicit form Q15078 **Q**, and Q15078-PRO_0000004795 **F**. The source uses both identifiers. An unqualified row would be a third kind of statement, with the form left unspecified.

| Assertion in this record | Q | F |
| --- | --- | --- |
| Alpha-tubulin binding | Affirmative, with an anatomical qualification | Explicit negative |
| Beta-tubulin binding | Affirmative, with the same qualification | Explicit negative |
| Part of the protein kinase 5 complex | Affirmative | Affirmative |

The first two rows use ISS evidence. The membership row uses IPI. The positive binding records carry `occurs_in(UBERON:0000955)`. The negative records do not carry that extension. The [independent recheck](../parallel/rounds/R03/R03-C-196-Q15078/review-02.md) also preserves an unresolved question about polymerization. If the simulator merged Q and F at the start, it could either invent a conflict about one form or allow the wrong form to bind.

## Write a claim before you write a rule

```python
Q = product("Q15078", exact="Q15078")  # the base accession, explicitly used as a form
F = product("Q15078", exact="Q15078-PRO_0000004795")  # a processed product

alpha_tubulin_binding = enables("alpha-tubulin binding")

tubulin_Q = claim(
    subject=Q,
    relation=alpha_tubulin_binding,
    applies=occurs_in("UBERON:0000955"),
    support=support("ISS", row=431189),
)

tubulin_F = claim(
    subject=F,
    relation=~alpha_tubulin_binding,  # an explicit negative
    support=support("ISS", row=431145),
)
```

A claim records grounds for an author’s choice. It has no clock. In Python it is a plain value. Declaring one creates nothing in the simulated cell. A rule needs a subject in the simulated cell, an accessible partner, a condition under which an encounter may occur, a law for it and an effect.

Suppose the modeler accepts the two claims in their recorded scope, supplies a matching context and puts one free copy of each form there. An author asking which of these two copies has affirmative support for this capacity gets Q. An author asking how many are bound gets no answer from these lines. Add a starting inventory of zero contacts and the initial bound count becomes exactly zero. What happens later still needs a rule.

```python
cell = Cell("neuron", source="One free copy of each form. A teaching start.")
q1 = cell.subject("q1", "CDK5R1 copy", form=Q)
f1 = cell.subject("f1", "CDK5R1 copy", form=F)

context = [occurs_in("UBERON:0000955")]  # the modeler supplies a matching context

model = compose(cell, cdk5r1)

# Which of these two copies has affirmative support for this capacity?
supported = model.supported(alpha_tubulin_binding, context=context)

# How many are bound? These lines declare no contacts, so the question has nothing to read.
asked_too_soon = run(model, label="claims only", until=1 * T, start={})

# Add a starting inventory of zero contacts. The count at the opening is now exactly zero.
with_inventory = Cell("contacts", source="A supplied starting inventory.")
site = with_inventory.subject("tubulin", "alpha-tubulin")
contacts = with_inventory.count(site, "contacts")

counted = compose(cell, cdk5r1, with_inventory)
opening = run(
    counted, label="zero contacts at the opening", until=1 * T, start={contacts: 0 * each}
)
```

`supported` is `('q1',)`. Without the matching context it is empty, because the affirmative claim was recorded with its anatomical qualification. Asking `asked_too_soon` for the contacts at its opening returns *inapplicable*: no contribution declares a contact. Asking `opening` returns a known zero.

## Write the family once, vary the rows

A family description can supply the same holding states, count units and contact representation for both forms. Let each row name its own supported capacities, exclusions and unresolved choices. A run binds actual copies to rows. A copy that changes form keeps its history when the model declares continuity. A replacement molecule at the same address receives a new identity.

Consider a different [record with 23 matches in a broad binding search and one under an exact designation](../parallel/rounds/R03/R03-A-113-Q6DN90/draft-02.md). A stricter query changes the evidence returned. It cannot consume 22 partners or establish the absence of an activity in the cell. Keep the search result in the evidence record. Change a biological state only through an explicit initialization or modeled occurrence.

### Five questions worth asking at import

1. **Which identifier is attached to this particular assertion?** Keep a blank form, a base accession explicitly used as a form and a processed product distinguishable.
2. **What relation is asserted?** Presence, membership, activity, binding capacity and regulation permit different uses. A negative effect on a process differs from an assertion that a function is absent.
3. **Which qualifications belong together?** In [OS9](../parallel/rounds/R03/R03-D-078-Q13438/draft-02.md) a partner and process restriction qualify one claim together. Moving one restriction to a neighboring claim changes its meaning.
4. **Why is the assertion supported?** Preserve the evidence code, reference, supporting identifier and extension as separate fields. A supporting identifier can point to an inference source. It need not be the interacting partner.
5. **Which choice made this runnable?** Link each assumption to the law it enables. Let the author choose to withhold a disputed rule and name the outputs that depend on it.

When positive and negative evidence genuinely apply to the same subject and context, keep both. The [DPEP3 comparison](../parallel/rounds/R03/synthesis-070/pairs.md#block-067) illustrates why. One run can withhold the disputed activity. Two other runs can explore the consequences of accepting different accounts. The evidence ledger stays the same in all three.

## What Python forced here

- **A claim is a value.** It has no ports, no state and no clock. A ledger of claims joins a model as a contribution without a law.
- **Three ways to name a form.** `product("Q15078")` leaves the form blank. `product("Q15078", exact="Q15078")` uses the base accession as the form. A processed product carries its own identifier. The three are different values, so import question 1 cannot be skipped by accident.
- **`~` is the recorded NOT.** `~alpha_tubulin_binding` is an explicit negative. Having no claim is a different statement.
- **Merging forms invents a dispute.** `cdk5r1.disputes()` is empty. `cdk5r1.merging_forms().disputes()` holds one conflict that no source asserted.
- **Not translated.** The link from a claim to the law it grounds, and the family description with one row for each form. No block on this page declares a rule. [G12](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Can this filament still grow?](01-filament.md) · [Contents](README.md) · [Changing references →](03-references.md)
