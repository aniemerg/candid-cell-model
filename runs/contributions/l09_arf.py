"""An optional p14ARF pulse can divert nuclear SUMO transfer capacity.

R03 Q8N726 row 545590 EXP identifies ARF, distinct from p16. FEBS Lett
doi:10.1016/S0014-5793(02)03310-0 reports accumulation of SUMO1-MDM2
with p14ARF. Model facilitation without assuming direct catalytic transfer.
PMC5417816 links SUMO-competent NAB1 to repression in HepG2 reporter
experiments. Pool charged UBC9 capacity across compatible SUMO forms.
This is not evidence for identical paralog requirements in the two routes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_nab1 import nab1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Allocation(Component):
    source = (
        "Q8N726 GO:0019789. One effective SUMO transfer per client. "
        "Assume 1 T at unit inputs on both routes. Represent only "
        "the ARF-dependent MDM2 increment. Borrow 2 T residence from "
        "the NAB1 reporter for constitutive MDM2 tag removal."
    )
    arf: Stock = reads_amount(U)
    mdm: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    editing = parameter(0.5 / T, nonnegative=True)
    tag = cycle(rate=transfer * arf * mdm * charged,
                per_cycle=[spend(1, mdm), spend(1, charged), form(1, modified), form(1, free)])
    reset = cycle(rate=editing * modified,
                  per_cycle=[spend(1, modified), form(1, mdm), form(1, released)])
    license = cycle(rate=activation * inactive * charged,
                    per_cycle=[spend(1, inactive), spend(1, charged), form(1, competent), form(1, free)],
                    publish_extent=True)


arf = cell.stock(nucleus, "active_p14arf", U)
mdm = cell.stock(nucleus, "available_mdm2", U)
modified = cell.stock(nucleus, "sumo1_mdm2", U)
inactive = cell.stock(nucleus, "additional_unmodified_nab1", U)
charged = cell.stock(nucleus, "precharged_ubc9", U)
free = cell.stock(nucleus, "free_ubc9", U)
released = cell.stock(nucleus, "released_sumo1", U)
allocation = Allocation(arf=arf, mdm=mdm, modified=modified, inactive=inactive,
                        competent=nab1, charged=charged, free=free, released=released)
parts: tuple[Component, ...] = (
    allocation, Access(pool=charged).named("charged_ubc9_access"),
    # l09_klhdc3 captures ARF beside the loss below. One policy, published here.
    Access(pool=arf).named("active_p14arf_access"),
    degradation(arf, 0.1 / T, source="Assume 10 T lifetime as for nuclear readers."),
)
# Supply additional NAB1 and ARF for the comparison. Pre-existing NAB1
# is unchanged. Charged + free conserves UBC9. Released SUMO is uncharged.
start: dict[Stock, Quantity] = {
    arf: 0 * U, mdm: 0.5 * U, modified: 0 * U, inactive: 0 * U,
    charged: 0.5 * U, free: 0 * U, released: 0 * U,
}
