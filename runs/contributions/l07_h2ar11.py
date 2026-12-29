"""R-HSA-5205867, PMID 21774791. PRMT1 encounter on canonical H2A R11.

Track first transfer only on an exposed subset of mature H2A tails.
Supply up to the available canonical cohort in a short fixed-histone
comparison. This label inventory adds no H2A chains. R29-associated
gene repression cannot be assigned to R11 from this evidence.

Compare 0 and 0.5 U exposed R11 at fixed PRMT1. Until transfer or
dissociation, the enzyme is unavailable for H4R3 writing, which
changes TDRD3 recruitment. A completed transfer returns PRMT1, one
SAH and one monomethyl site excluded from repeat first transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt1 import active
from runs.nuclear_inventory import cell, nucleus


class R11Binding(BAF45Binding):
    source = "Assume reversible 1/(U T) encounter and 0.5/T release before methylation."


class R11Transfer(Component):
    source = "Borrow PRMT1 0.25/T turnover at unit SAM for the bound intermediate."
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    k = parameter(0.25 / (U * T), nonnegative=True)
    transfer = cycle(rate=k * complexed * donor,
                     per_cycle=[spend(1, complexed), form(1, enzyme), form(1, marked),
                                move(1, donor, spent)], publish_extent=True)


bare = cell.stock(nucleus, "exposed_h2ar11", U)
bound = cell.stock(nucleus, "prmt1_h2ar11", U)
mono = cell.stock(nucleus, "h2ar11me1", U)
parts: tuple[Component, ...] = (
    R11Binding(scaffold=bare, partner=active, assembled=bound),
    R11Transfer(complexed=bound, donor=sam, spent=sah, enzyme=active, marked=mono),
    RemodelerAccess(pool=active).named("prmt1_nuclear_access"),
    RemodelerAccess(pool=bound).named("h2ar11_transfer_access"),
)
start: dict[Stock, Quantity] = {bare: 0 * U, bound: 0 * U, mono: 0 * U}
