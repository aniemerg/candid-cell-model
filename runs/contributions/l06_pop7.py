"""Supply incomplete P and MRP sets that lack the P3 dimer and RPP40.
Compare RPP40 allocation, leader cleavage and MRP access to post-A1.
Count one POP7 per dimer through downstream states, including MRP sets
that release RMP24. Initial assembled sets already contain their dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_rpp40 as shared
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class P3Loading(Component):
    source = (
        "O75817 PMID 30454648 human RNase P, PMID 20215441 human "
        "RPP20:RPP25 1:1 dimer binds MRP P3 with nanomolar affinity. "
        "Assume common recruitment to P and MRP before RPP40. Assume "
        "1/(U T) encounters and 1/T free dimer dissociation with stable "
        "incorporation during pulse. MRP input already contains RMP24."
    )
    pop7: Stock = reads_amount(U)
    rpp25: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    p: Stock = reads_amount(U)
    mrp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=binding * pop7 * rpp25, per_cycle=[move(1, pop7, dimer), spend(1, rpp25)])
    release = cycle(rate=off * dimer, per_cycle=[move(1, dimer, pop7), form(1, rpp25)])
    load_p = cycle(rate=binding * dimer * first,
                   per_cycle=[move(1, first, p), spend(1, dimer)], publish_extent=True)
    load_mrp = cycle(rate=binding * dimer * second,
                     per_cycle=[move(1, second, mrp), spend(1, dimer)], publish_extent=True)


pop7, rpp25, dimer, first, second = (
    cell.stock(nucleus, name, U) for name in (
        "free_pop7", "free_rpp25", "pop7_rpp25", "rnase_p_before_p3_rpp40", "mrp_before_p3_rpp40",
    )
)
parts: tuple[Component, ...] = (
    P3Loading(pop7=pop7, rpp25=rpp25, dimer=dimer, first=first, second=second,
              p=shared.p_partners, mrp=shared.mrp_partners),
    shared.SubunitAccess(free=pop7).named("pop7_access"),
    shared.SubunitAccess(free=rpp25).named("rpp25_access"),
    *(rule for stock in (pop7, rpp25) for rule in (
        synthesis(stock, 0 * U / T, source="Optional assembly pulse."),
        degradation(stock, 0.1 / T, source="Borrow RPP40 10 T free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pop7, rpp25, dimer, first, second)}
