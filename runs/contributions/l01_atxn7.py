"""Human SAGA DUB module, PMID 21746879. Compare H2B ubiquitin
release and GANP completion at fixed nuclear ENY2 with increasing
ATXN7. No inference of transcript induction from H2Bub alone.
Existing module supply includes ATXN7. For a resolved pulse replace
that supply and initial module with matched unfinished pairs. Count
one ATXN7 per added module and active DUB, allowing module retirement.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_eny2 import GanpCompletion
from runs.contributions.l07_eny2 import module
from runs.nuclear_inventory import cell, nucleus


class AtaxinAssembly(GanpCompletion):
    source = (
        "PMID 21746879 human recombinant USP22 activation by partners. "
        "Assume one ATXN7 joins one USP22:ATXN7L3 before ENY2 binding. "
        "Order and stable pair are provisional. Borrow nuclear GANP "
        "1 T encounter at unit inputs and omit residual partial activity."
    )


pair = cell.stock(nucleus, "usp22_atxn7l3_before_atxn7", U)
ataxin = cell.stock(nucleus, "available_atxn7", U)
parts: tuple[Component, ...] = (
    AtaxinAssembly(partial=pair, subunit=ataxin, carrier=module),
)
start: dict[Stock, Quantity] = {pair: 0 * U, ataxin: 0 * U}
