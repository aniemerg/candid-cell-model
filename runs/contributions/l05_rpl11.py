"""Deliver new RPL11 and RPL5 together for 5S RNP formation.

P62913 PMID 32669547. PMC9647041 reports human HEATR3 association
with both proteins. Borrow paired transport from yeast Syo1 as a
hypothesis. Assume one scaffold per pair, rapid return after nuclear
release and buffered import machinery. Direct unpaired RPL5 import
remains available and competes for the same newly translated protein.

At equal stable RPL11 and RPL5 template inputs vary HEATR3. Compare
5S RNP incorporation versus MDM2 occupancy. Count each cargo once in
the ternary state and again only after release into its nuclear pool.
Include occupied HEATR3 in its inventory and engaged in ribosome totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_rpl5 as five, translation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Heatr3Import(Component):
    source = "Borrow RPL5 1 T transit and 5S RNP unit-input association."
    new: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * new * partner * scaffold,
                    per_cycle=[move(1, scaffold, loaded), spend(1, new), spend(1, partner)])
    delivery = cycle(rate=transit * loaded,
                     per_cycle=[move(1, loaded, scaffold), form(1, nuclear), form(1, imported)], publish_extent=True)


message, engaged, new, scaffold, loaded = (cell.stock(cytosol, name, U) for name in (
    "rpl11_mrna", "rpl11_ribosomes", "new_rpl11", "free_heatr3", "heatr3_rpl11_rpl5",
))
parts: tuple[Component, ...] = (
    translation.Translation(message=message, free=translation.free, engaged=engaged, product=new).named("translate_rpl11"),
    Heatr3Import(new=new, partner=five.protein, scaffold=scaffold, loaded=loaded,
                 nuclear=five.rpl11, imported=five.imported),
    Access(pool=new).named("rpl11_access"),
    Access(pool=scaffold).named("heatr3_access"),
    synthesis(scaffold, 0 * U / T, source="Optional cytosolic HEATR3 supply."),
    degradation(scaffold, 0.1 / T, source="Assume 10 T free carrier lifetime."),
    degradation(new, 0.1 / T, source="Match RPL5 free loss without mapping hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, new, scaffold, loaded)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_heatr3 = measured_lifetime("HEATR3", scaffold)
parts = life_heatr3.renew(parts)
start.update(life_heatr3.start)
