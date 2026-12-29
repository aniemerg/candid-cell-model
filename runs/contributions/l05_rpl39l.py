"""Q96EH5 PMID 25901680. Mouse structures in
doi:10.1038/s41586-022-05508-0 support RPL39L at the eL39
position. Transfer this choice to an optional human germ-cell
cohort. Assume nuclear arrival before competition with RPL39
and equal encounter scales. No exchange on mature particles
or inferred difference in elongation or folding.

At fixed incomplete particles vary RPL39L template input.
Compare conventional RPL39 incorporation and RPL7A loading.
Each capture extent counts one retained paralog through
maturation. Sum both extents for the loss of incomplete sets.
One shared ribosome returns per newly translated RPL39L.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l05_rpl39 as parent, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ParalogueEntry(Component):
    source = "Assume RPL35A-like 1 T pooled import."
    chain: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=chain, target=imported, rate=transit * chain)


message, engaged, chain = (cell.stock(cytosol, name, U) for name in (
    "rpl39l_mrna", "rpl39l_ribosomes", "new_rpl39l",
))
imported = cell.stock(nucleus, "nuclear_rpl39l", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_rpl39l"),
    ParalogueEntry(chain=chain, imported=imported),
    parent.TunnelAssembly(free=imported, incomplete=parent.incomplete, ready=parent.waiting).named("rpl39l_capture"),
    Access(pool=parent.incomplete).named("el39_site_access"),
    Access(pool=imported).named("rpl39l_access"),
    degradation(imported, 0.05 / T, source="Borrow free nuclear RPL39 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, chain, imported)}
