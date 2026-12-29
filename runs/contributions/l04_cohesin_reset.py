"""R-HSA-2545253 and PMID 22885700. Begin after WAPAL-mediated
arm release in prometaphase. Track both SMC3 acetyl groups, PDS5
and WAPAL. Follow HDAC8 hydrolysis (RHEA:58196) with buffered
water and acetate release. Reactome's reverse acetyl-CoA transfer
does not describe the hydrolase chemistry.

Assume shared HDAC8 and acetate access after envelope breakdown.
Pool unspecified phosphates with mitotic exit modifications.
After exit assume rapid dephosphorylation and reloading into
ESCO1-accessible positions while retaining PDS5. Compare next
sororin capture for equal released complexes at varying HDAC8.
One WAPAL returns per fully recycled ring, two acetates per reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_esco1 as arm, l09_hdac8 as hd
from runs.contributions.l07_mis18 import renewal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArmReturn(Component):
    source = "Assume 1 T interphase reload matching arm PDS5 association at unit input."
    released: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    wapal: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    reload = cycle(rate=k * released * (1 - renewal.mitotic),
                   per_cycle=[move(1, released, ready), form(1, wapal)], publish_extent=True)


double, single, bare, wapal = states = tuple(cell.stock(cytosol, key, U) for key in (
    "released_cohesin_pds5_wapal_ac2", "released_cohesin_pds5_wapal_ac1",
    "released_cohesin_pds5_wapal", "returned_wapal",
))
parts: tuple[Component, ...] = (
    # Accessible HDAC8 scale before the nucleosome penalty, per remaining site.
    *(hd.K9Hydrolysis(enzyme=hd.active, substrate=x, free=y, released=hd.acetate,
                      activity=n * 0.4 / (U * T)).named(f"smc3_ac{n}_reset")
      for x, y, n in ((double, single, 2), (single, bare, 1))),
    ArmReturn(released=bare, ready=arm.ready, wapal=wapal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
