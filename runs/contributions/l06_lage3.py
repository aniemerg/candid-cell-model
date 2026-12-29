"""At fixed OSGEP, vary LAGE3 and follow GON7 partition and t6A transfer.
Count LAGE3 in the scaffold, trimer, added core and added active KEOPS.
Each assembly order consumes one of each protein per pentamer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_tprkb import pair, scaffold
from runs.contributions.l06_gon7 import gon7
from runs.contributions.l05_keops import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LageScaffold(Component):
    source = (
        "Q14657, PMID 31481669, PDB 6GWJ human GON7:LAGE3:OSGEP "
        "and DOI 10.1038/s42003-021-01683-4 support these interfaces. "
        "Assume stable 1:1 LAGE3:OSGEP on this pulse, allowing GON7 "
        "capture either before or after PRPK:TPRKB docking. No preferred "
        "order inferred. Match the core 1 T association at unit inputs "
        "and allow 2/T access to each shared assembly pool."
    )
    lage: Stock = reads_amount(U)
    osgep: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    gon: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    dimers = share(dimer, capacity=limit * dimer, grant=proportional)
    factors = share(gon, capacity=limit * gon, grant=proportional)
    partners = share(partner, capacity=limit * partner, grant=proportional)
    associate = cycle(rate=binding * lage * osgep,
                      per_cycle=[move(1, lage, dimer), spend(1, osgep)])
    recruit = cycle(rate=binding * dimer * gon,
                    per_cycle=[move(1, dimer, trimer), spend(1, gon)])
    dock = cycle(rate=binding * trimer * partner,
                 per_cycle=[move(1, trimer, product), spend(1, partner)], publish_extent=True)


lage, osgep, trimer = (
    cell.stock(cytosol, name, U) for name in ("free_lage3", "free_osgep", "gon7_lage3_osgep")
)
assembly = LageScaffold(lage=lage, osgep=osgep, dimer=scaffold, gon=gon7,
                        trimer=trimer, partner=pair, product=active)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lage, osgep, trimer)}
