"""Reactome R-HSA-9768618, Hep-2 CDH1 repression (PMID 25875782).
Only the free template can initiate. Capture by either loaded AGO2
cohort leaves earlier commitments intact. Borrow the cellular translation
and basal decay scales (1/T completion and 0.25/T shortening). Count one
ER-targeted nascent chain per completion. Assume efficient targeting.
Signal cleavage and glycan processing precede CANX, CK2 and catenin
capture in the downstream route (precursor context PMID 22375065). Limit
combined precursor capture to two encounters per T as for beta-catenin.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import translation as tr
from runs.contributions.l05_mir10b import message, inactive
from runs.contributions.l06_cdh1_spc import nascent
from runs.contributions.l06_procdh1 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinAccess(Component):
    source = __doc__
    precursor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)


engaged = cell.stock(cytosol, "cdh1_ribosomes", U)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cdh1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=nascent).named("cdh1_translation"),
    CadherinAccess(precursor=precursor),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
