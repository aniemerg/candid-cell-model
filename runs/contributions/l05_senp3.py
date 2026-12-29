"""Q9H4L4 PMID 19680224 supports nucleoplasmic redistribution and
p300 editing in human cells. Represent the mobile fraction by a slow
exchange from nucleolus. No dynamic redox trigger. Each tag consumes
one charged UBC9 and releases discharged enzyme. Restore the same
mature paralog on hydrolysis. No SUMO1 editing by this route.

Assume singly tagged p300 is unavailable to the shared coactivator
pool until reset. This extends the HIF observation to a limiting
pool comparison. Compare RARB2 access and 32S processing as SENP3
redistributes. Loss remains on the returning nucleolar form.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_npm1_senp3 import senp3, two, three, NpmRelease
from runs.contributions.l07_p300_sumo import P300Transfer, p300, free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SenpThreeExchange(Component):
    source = "Assume one mobile per ten nucleolar at equilibrium without loss."
    resident: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    leave = parameter(0.05 / T, nonnegative=True)
    enter = parameter(0.5 / T, nonnegative=True)
    outward = flow(source=resident, target=mobile, rate=leave * resident)
    inward = flow(source=mobile, target=resident, rate=enter * mobile)


mobile = cell.stock(nucleus, "nucleoplasmic_senp3", U)
parts: tuple[Component, ...] = (
    SenpThreeExchange(resident=senp3, mobile=mobile),
    Access(pool=senp3).named("nucleolar_senp3_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}
# Match the 1/(U T) p300 transfer and NPM1 editing scales.
for label, pool in (("sumo2_ep300", two), ("sumo3_ep300", three)):
    tagged = cell.stock(nucleus, label, U)
    parts += (
        P300Transfer(loaded=pool.charged, spent=free, reader=p300,
                     modified=tagged).named(label + "_transfer"),
        NpmRelease(protease=mobile, tagged=tagged, plain=p300,
                   sumo=pool.mature).named(label + "_edit"),
    )
    start[tagged] = 0 * U
