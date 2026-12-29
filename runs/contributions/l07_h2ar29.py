"""R-HSA-5229203, PMID 21774791. PRMT6 produces H2AR29me2.

The association with repressed genes does not resolve a causal rate.
Model instead reversible access to canonical nucleosomes. Assume one
enzyme temporarily excludes PRC1 and SRCAP while addressing R29 on
a K119-free dimer. Select by the fraction of the four canonical R29
labels in each state, with rapid mixing between encounters.

Each held state counts once in canonical positions, enzyme and R29
balances. Transfer releases the unchanged K119 handle plus the updated
R29 label. Thus repeated exchange cannot reset R29. At scarce SAM
longer occupancy can limit H2A.Z deposition. One SAH per methyl.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt6 import prmt6
from runs.nuclear_inventory import cell, h2a, nucleus


class R29Encounter(Component):
    source = "Assume PRMT6 H4R3 encounter, release and transfer scales at full label availability."
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    label: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=k * enzyme * site * (label / (4 * U)),
                 per_cycle=[spend(1, enzyme), spend(1, site), move(1, label, held)])
    leave = cycle(rate=off * held, per_cycle=[form(1, enzyme), form(1, site), move(1, held, label)])
    transfer = cycle(rate=activity * held * donor,
                     per_cycle=[form(1, enzyme), form(1, site), move(1, held, product),
                                move(1, donor, spent)], publish_extent=True)


bare, mono, double, first, second = (cell.stock(nucleus, "h2ar29_" + name, U)
                                     for name in ("free", "me1", "me2", "prmt6_first", "prmt6_second"))
parts: tuple[Component, ...] = ()
for name, before, bound, after in (("r29_first", bare, first, mono), ("r29_second", mono, second, double)):
    parts += (
        R29Encounter(enzyme=prmt6, site=h2a, label=before, held=bound,
                     product=after, donor=sam, spent=sah).named(name),
        RemodelerAccess(pool=bound).named(name + "_access"),
    )
start: dict[Stock, Quantity] = {bare: 4 * U, mono: 0 * U, double: 0 * U, first: 0 * U, second: 0 * U}
