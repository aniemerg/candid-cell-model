"""Vary nuclear RPS15 supply and follow METTL5 substrate access and
RIOK2 release. Each exported particle retains one 18S coding set and
one RIOK2 until cytosolic maturation. Include the RPS15-bound state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import l06_riok2 as rio
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ExportCompetence(Component):
    source = (
        "P62841, PMID 16037817 human HeLa 18S-E export depends on "
        "RPS15. Assume one RPS15 incorporated by export on this added "
        "route. Pool prior association into a final commitment at the "
        "RIOK2 unit-input loading scale. No ordering relative to RIOK2 "
        "or direct receptor contact inferred. Other exits have implicit "
        "RPS15. Borrow the same pore transit rate."
    )
    protein: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    load = cycle(rate=capture * protein * precursor,
                 per_cycle=[move(1, precursor, competent), spend(1, protein)])
    export = flow(source=competent, target=exported, rate=rio.entry.transit * competent,
                  publish_total=True)


protein = cell.stock(nucleus, "free_rps15", U)
competent = cell.stock(nucleus, "riok2_rps15_pre40s", U)
route = ExportCompetence(protein=protein, precursor=rio.loaded, competent=competent, exported=rio.exported)
parts: tuple[Component, ...] = (
    route, Access(pool=protein).named("rps15_access"),
    synthesis(protein, 0 * U / T, source="Optional nucleolar delivery."),
    degradation(protein, 0.1 / T, source="Borrow 10 T RPS15A lifetime, no hours mapping."),
)
start: dict[Stock, Quantity] = {protein: 0 * U, competent: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rps15 = measured_lifetime("RPS15", protein)
parts = life_rps15.renew(parts)
start.update(life_rps15.start)
