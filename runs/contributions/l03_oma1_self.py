"""RE-9840532. Active OMA1 cuts itself, which ends its own activity.

Reactome R-HSA-9840532, in the cellular response to mitochondrial
stress: OMA1 self-cleaves, with OMA1 Q96E52 as catalyst, input and
output of the same reaction.

l03_oma1 keeps an activated IMS-facing OMA1 that processes OPA1, and
l03_dele1_cut and l03_oma1_yme use the same pool for DELE1 cleavage and
for retiring YME1L1 hexamers. It leaves by one assumed first-order loss
of 0.5/T, which stands in for every route at once. The self-cleavage
that actually ends a stress response was not among them, so the pool
could not limit itself: how long OPA1 processing and DELE1 release
continue did not depend on how much OMA1 was active.

Here one active protease cuts another, second order in the pool, and
the cleaved chain leaves as a remnant. Another component sees the
response become self-limiting and steeper in OMA1: a large activated
pool empties faster than a small one, so after a stress pulse OPA1
short forms, the released DELE1 that drives HRI through l03_dele1_hri,
and YME1L1 retirement all stop sooner. The existing first-order loss is
kept as the other routes, now the slower of the two at a unit pool.

Limits. The event gives no rate and no fragment, so the coefficient is
assumed and the product is counted as chain equivalents, not a named
species. Autocatalysis in trans is the form chosen; a cis mechanism
would be first order and is not distinguished here. Active OMA1 starts
at zero in l03_oma1, so the default cell is unchanged until a stress
pulse supplies it. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_oma1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelfCleavage(Component):
    source = (
        "R-HSA-9840532 for the reaction; no rate is given there. Assume "
        "0.5/(U T), so at the 1 U scale this pool uses the self-cut "
        "matches the 0.5/T first-order loss of l03_oma1 and overtakes "
        "it above that. One chain destroyed per cut, the catalyst "
        "retained, water buffered."
    )
    protease: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * protease * protease,
                per_cycle=[spend(1, protease), form(1, remnants)], publish_extent=True)


remnants = cell.stock(cytosol, "self_cleaved_oma1_chain_equivalents", U)
parts: tuple[Component, ...] = (
    SelfCleavage(protease=active, remnants=remnants).named("l03_oma1_self_cleavage"),
)
# Active OMA1 is drawn by its own loss in l03_oma1 and by this cut, so it
# needs the policy added there. Illustrative: pulse active OMA1 at two
# levels and compare OPA1 short forms and released DELE1 over time.
start: dict[Stock, Quantity] = {remnants: 0 * U}
