"""Accept the two claims in their recorded scope and put one free copy of each form in a cell."""

from cellmodel import Cell, T, compose, each, occurs_in, run

from .claims import F, Q, alpha_tubulin_binding, cdk5r1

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
