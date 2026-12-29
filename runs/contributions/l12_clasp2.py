"""PMID 22467876, mitotic CLASP2 plus-end tracking and EB1
binding. Lump CDK1 S741/S775 priming into a two-transfer step
and count one representative subsequent GSK3 mark per cluster.
Assume free eligible cytosolic GSK3B is competent until tagged.

At fixed cyclin B1-CDK1 vary FBXO17 turnover and compare terminal
pair maturation. Primed molecules retain direct protection until
secondary marking. Restrict the primed pool to the cortical route
during this pulse. Count two phosphates on each primed or protected
molecule and four on each excluded molecule. No reset during entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_clasp2 import (
    InterfaceProtection, free, tethered, interface, tip, sites, phosphate_c,
)
from runs.contributions.l06_ireb2 import pair, atp_c, adp_c
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrackingSwitch(Component):
    source = (
        "Assume two effective transfers per 2 T at unit kinase and "
        "ATP for each stage. Select only exposed CLASP2. Treat "
        "terminal protection as EB-dependent as in l01_clasp2."
    )
    cdk: Stock = reads_amount(U)
    gsk: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    excluded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    prime = cycle(rate=transfer * cdk * available * atp,
                  per_cycle=[move(1, available, primed), move(2, atp, adp)])
    mark = cycle(rate=transfer * gsk * primed * atp,
                 per_cycle=[move(1, primed, excluded), move(2, atp, adp)], publish_extent=True)


primed, protected, excluded = states = tuple(cell.stock(cytosol, "clasp2_" + key, U)
                                            for key in ("cdk_primed", "primed_tip", "cdk_gsk_marked"))
parts: tuple[Component, ...] = (
    Access(pool=primed).named("primed_clasp2_access"),
    TrackingSwitch(cdk=pair, gsk=client, available=free, primed=primed, excluded=excluded,
                   atp=atp_c, adp=adp_c),
    InterfaceProtection(cortex=tethered, free=primed, exposed=interface, protected=protected,
                        terminal=tip, mature=sites, pi=phosphate_c).named("primed_clasp2_protection"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
