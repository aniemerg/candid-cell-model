"""doi:10.7554/eLife.86151. NCS1 shields Ric-8A from CK2
and Ca restores exchange activity. PMC6526509 biochemical work
on dual phosphorylation supports enhanced G alpha q folding.
Follow only the newly primed chaperone cohort, assuming negligible
folding before both transfers. No exchange reaction inferred for
the nascent client. Replace an equal fraction of free RIC8A input.

Compare GNAQ maturation and CEP89 docking. Assume mobile mature
NCS1 accesses both compartments. Occupied NCS1 holds one RIC8A.
Two ATP debits per completed activation, with phosphates retained
until retirement. Use existing mature supply and turnover unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_cep89 import adaptor
from runs.contributions.l02_ric8a import free
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, active, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RicShield(Component):
    source = (
        "Borrow CEP89 unit capture and 2 T residence. Assume double "
        "release hazard at 1 U cytosolic calcium, a fixed-volume "
        "proxy with rapid equilibration and negligible ion depletion."
    )
    sensor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    stimulated = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * client * sensor,
                 per_cycle=[move(1, client, held), spend(1, sensor)])
    release = cycle(rate=(basal + stimulated * signal) * held,
                    per_cycle=[move(1, held, client), form(1, sensor)], publish_extent=True)


class RicPriming(CadherinTailTransfer):
    source = "Borrow CK2 unit transfer and 1 U ATP midpoint. Pool order of two events."


bare, held, mono = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ric8a_before_ck2", "ncs1_ric8a", "ric8a_one_phosphate",
))
parts: tuple[Component, ...] = (
    Access(pool=adaptor).named("ncs1_partition"),
    Access(pool=bare).named("ric8a_priming_access"),
    RicShield(sensor=adaptor, client=bare, held=held, signal=calcium),
    *(RicPriming(kinase=active, before=a, after=b, atp=atp_c, adp=adp_c).named("ric8a_ck2_" + tag)
      for tag, a, b in (("first", bare, mono), ("second", mono, free))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
