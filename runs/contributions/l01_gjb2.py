"""Reactome R-HSA-451056. Start from assembled ERGIC Cx26 connexons.
Compare neighboring cAMP at equal local stimulation and opposing Cx26
with or without the incoming cohort. Each local state counts six GJB2.
Each docked junction additionally retains one opposing hexamer.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_gjc1 import neighbor
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_adrb1 import camp
from runs.contributions import l11_exocyst as ex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Connexin26Transfer(Component):
    source = (
        "PMID 16159960, live imaging supports Golgi transit with different "
        "microtubule dependence from Cx43. Use a track-independent 2 T "
        "transit to a post-Golgi carrier and borrow GJA1 exocyst and "
        "SNARE requirements. PMID 18378798, paired cells, Cx26 cAMP/K+ "
        "permeability ratio 0.027 supports cAMP passage. Borrow effective "
        "Cx45 contact and exchange rates for equal volumes. The ratio "
        "does not determine an absolute transport rate."
    )
    incoming: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(outside, capacity=limit * outside, grant=proportional)
    dispatch = flow(source=incoming, target=mobile, rate=transit * incoming)
    dock = cycle(rate=docking * local * opposing,
                 per_cycle=[spend(1, local), spend(1, opposing), form(1, junction)])
    send = flow(source=inside, target=outside, rate=passage * junction * inside, publish_total=True)
    receive = flow(source=outside, target=inside, rate=passage * junction * outside, publish_total=True)


incoming, mobile, held, surface, opposing, paired = (
    cell.stock(cytosol, stage + "_gjb2_hexamer", U)
    for stage in ("ergic", "mobile", "tethered", "surface", "neighbor", "paired")
)
parts: tuple[Component, ...] = (
    # The Cx26 homomer here and the mixed Cx26:Cx32 connexon of
    # l11b_mixed_connexon_junction both dock against the apposed hexamer cohort.
    Access(pool=opposing).named("neighbor_gjb2_hexamer_access"),
    Connexin26Transfer(incoming=incoming, mobile=mobile, local=surface, opposing=opposing,
                       junction=paired, inside=camp, outside=neighbor),
    ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=surface,
               ready=ex.ready, cis=ex.cis).named("gjb2_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (incoming, mobile, held, surface, opposing, paired)}
