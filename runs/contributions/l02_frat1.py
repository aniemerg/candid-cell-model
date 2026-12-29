"""Q92837 588884 (IDA, PMID 12223487). PMID 22064483 reports export
of a Frat-GSK3beta complex in pluripotent cells. Assume FRAT1 shuttling
in a context where the exported kinase cohort is eligible for the
l09_fbxo17 pathway after release. No universal tagging requirement,
kinase catalysis or new kinase production. Track one added nuclear
pool through a single outward pass with adapter recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_fbxo17 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class FratExport(Component):
    source = (
        "Assume one functional adapter per kinase, rapid cytosolic "
        "disengagement, stable adapter and implicit transport machinery. "
        "Match transit and return to the l09_fbxo17 1 T exchange scale."
    )
    adapter: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    departure = parameter(2 / T, nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * adapter * kinase,
                 per_cycle=[spend(1, adapter), spend(1, kinase), form(1, bound)])
    export = flow(source=bound, target=exported, rate=transit * bound, publish_total=True)
    release = cycle(rate=departure * exported,
                    per_cycle=[spend(1, exported), form(1, mobile), form(1, released)])
    recycle = flow(source=mobile, target=adapter, rate=recycling * mobile)


adapter = cell.stock(nucleus, "frat1", U)
kinase = cell.stock(nucleus, "free_gsk3b", U)
bound = cell.stock(nucleus, "frat1_gsk3b", U)
exported = cell.stock(cytosol, "frat1_gsk3b", U)
mobile = cell.stock(cytosol, "frat1", U)
route = FratExport(adapter=adapter, kinase=kinase, bound=bound, exported=exported,
                   mobile=mobile, released=client)
parts: tuple[Component, ...] = (route,)
# Match adapter supply to the 0.25 U reference cytosolic kinase pulse.
start: dict[Stock, Quantity] = {
    adapter: 0.25 * U, kinase: 0 * U, bound: 0 * U, exported: 0 * U, mobile: 0 * U,
}
