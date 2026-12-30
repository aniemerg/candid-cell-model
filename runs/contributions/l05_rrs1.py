"""P46777 Q15050. PMID 37291423 supports recruitment of Rpf2
and Rrs1 to nascent 5S RNP. Transfer structural order to human
BXDC1/RPF2 and RRS1. Count one of each per captured RPL5:RPL11:5S.
Treat capture as excluding MDM2. Lump subsequent docking, scaffold
rearrangement and factor return into one 60S entry as in l05_rpl5.

Set the implicit l05_rpl5 capture coefficient to zero for the
resolved comparison. At equal RPL5 vary RRS1 and compare MDM2
retention and GTPBP4 substrate arrival. Include held and completed
particles in 5S totals, and one processed RNA per completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_rpl5 as five
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PreFiveS(Component):
    source = "Match 1 T unit-input 5S assembly and docking. Assume stable recruitment until entry."
    rrs1: Stock = reads_amount(U)
    rpf2: Stock = reads_amount(U)
    rnp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * rrs1 * rpf2 * rnp,
                 per_cycle=[spend(1, rrs1), spend(1, rpf2), spend(1, rnp), form(1, held)])
    join = cycle(rate=docking * held * processed,
                 per_cycle=[spend(1, held), spend(1, processed), form(1, particle),
                            form(1, rrs1), form(1, rpf2)], publish_extent=True)


rrs1, rpf2, held = (cell.stock(nucleus, name, U) for name in (
    "available_rrs1", "available_bxdc1", "rrs1_bxdc1_5s_rnp",
))
parts: tuple[Component, ...] = (
    PreFiveS(rrs1=rrs1, rpf2=rpf2, rnp=five.rnp, held=held,
             processed=five.rix.processed, particle=five.rix.l06_gtpbp4.particle),
    *(rule for s, name in ((rrs1, "rrs1"), (rpf2, "bxdc1")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional nucleolar factor arrival."),
        degradation(s, 0.1 / T, source="Borrow 10 T free lifetime from HEATR3."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rrs1, rpf2, held)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rrs1 = measured_lifetime("RRS1", rrs1)
parts = life_rrs1.renew(parts)
start.update(life_rrs1.start)
