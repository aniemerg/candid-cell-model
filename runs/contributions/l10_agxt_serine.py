"""Human-GEM MAR04198 gives the net cytosolic balance. Localize the
enzyme to human liver peroxisomes per PMID 701275 and 3692927. Share
l12_agxt PLP dimers, pyruvate and alanine. Compare GRHPR substrate
delivery and LAT2 alanine access after a peroxisomal serine pulse.
One nitrogen transfers to pyruvate, preserving both C3 skeletons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l06_grhpr import substrate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate as bulk
from runs.contributions.l12_agxt import ala, enzyme, pyruvate
from runs.nuclear_inventory import cell


class SerineTransamination(Component):
    source = (
        "P21549 RHEA:22853. Select a finite local serine pool, pyruvate "
        "from the glyoxylate branch or cytosolic exchange, and net "
        "hydroxypyruvate export under GRHPR sink conditions. Borrow "
        "l12_agxt alanine exchange 0.1/T and glycine exit 0.5/T. "
        "Assume dilute independent activity at its unit-stock scale. "
        "Reuse AGXT lifetime without converting hepatocyte hours to T."
    )
    dimer: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    exchange = parameter(0.1 / T, nonnegative=True)
    export = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    enter = flow(source=bulk, target=local, rate=exchange * bulk)
    leave = flow(source=local, target=bulk, rate=exchange * local)
    transfer = cycle(rate=activity * dimer * local * serine,
                     per_cycle=[move(1, local, alanine), move(1, serine, hydroxy)],
                     publish_extent=True)
    deliver = flow(source=hydroxy, target=outside, rate=export * hydroxy, publish_total=True)


serine = cell.stock(peroxisome, "serine", U)
hydroxy = cell.stock(peroxisome, "hydroxypyruvate", U)
route = SerineTransamination(dimer=enzyme, bulk=bulk, local=pyruvate, serine=serine,
                            alanine=ala, hydroxy=hydroxy, outside=substrate)
parts: tuple[Component, ...] = (route, Access(pool=pyruvate).named("peroxisomal_pyruvate_access"))
start: dict[Stock, Quantity] = {serine: 0 * U, hydroxy: 0 * U}
