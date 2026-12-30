"""R-HSA-9770559. Human reconstitution and interaction studies
(PMIDs 10669729, 30257008) support CSTF3 bridging CSTF2 and CSTF1
and a 2:2:2 assembly. Use canonical CSTF2, omit the CSTF2T variant.
Assume CSTF2 enters with CSTF3 before nuclear CSTF1 capture, with
stable assembly during the pulse. Count two of each in both free
hexamer and FOS-associated hexamer. Start with two equivalents of
each for one potential unit. Hepatocyte CSTF3 half-lives (PMID
29449567) do not specify a hexamer lifetime in model T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CstfAssembly(Component):
    source = (
        "Assume 1 T per encounter at unit partners as in CFIm. "
        "Half the pair rate for unordered trimer pairs."
    )
    scaffold: Stock = reads_amount(U)
    binder: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=association * scaffold * binder,
                  per_cycle=[spend(1, scaffold), spend(1, binder), form(1, pair)])
    complete = cycle(rate=association * pair * partner,
                     per_cycle=[move(1, pair, trimer), spend(1, partner)])
    dimerize = cycle(rate=association * trimer * trimer / 2,
                     per_cycle=[spend(2, trimer), form(1, hexamer)], publish_extent=True)


one = cell.stock(nucleus, "available_cstf1", U)
two = cell.stock(cytosol, "available_cstf2", U)
three = cell.stock(cytosol, "available_cstf3", U)
pair = cell.stock(nucleus, "cstf3_cstf2", U)
trimer = cell.stock(nucleus, "cstf_trimer", U)
hexamer = cell.stock(nucleus, "cstf_hexamer", U)
parts: tuple[Component, ...] = (
    CstfAssembly(scaffold=three, binder=two, pair=pair, partner=one, trimer=trimer, hexamer=hexamer),
)
start: dict[Stock, Quantity] = {
    one: 2 * U, two: 2 * U, three: 2 * U, pair: 0 * U, trimer: 0 * U, hexamer: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=one).named("bl_l04_cstf_one_access"),
)
