"""Compare surface TFRC recovery and further iron uptake after matching
a finite ERC diversion. Include waiting in receptor and transferrin
totals. Do not release iron again. Leave TFR2 routing unchanged.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_tfr2 import returning1, tfrc, apo
from runs.contributions.l02_crmp2_micall1 import pair as crmp2_micall1
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlowRecycling(Component):
    source = (
        "P59190 RHEA:19669. PMID 16195351 identifies REP15 binding "
        "Rab15-GTP at recycling endosomes. Both depletion and excess "
        "impair return. Model the limiting-effector regime only. Assume "
        "one hydrolysis upon completed return, with local GAP implicit "
        "and a finite activated Rab pulse. Borrow rapid TFRC unit rate "
        "for docking and half that for slow exit. Set diversion to 1/T "
        "for equal nominal requests, zero keeps the rapid-only scenario. "
        "PMID 20801876: CRMP2 on MICAL-L1 restrains carriage to the ERC. "
        "Assume diversion halves at 1 U of the l02_crmp2_micall1 pair."
    )
    sorting: Stock = reads_amount(U)
    restraint: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    diversion = parameter(0 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sorting_access = share(sorting, capacity=ceiling * sorting, grant=proportional)
    complex_access = share(complex_pool, capacity=ceiling * complex_pool, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    divert = flow(source=sorting, target=waiting,
                  rate=diversion * sorting * half / (half + restraint))
    bind = cycle(rate=capture * active * effector,
                 per_cycle=[move(1, active, complex_pool), spend(1, effector)])
    leave = cycle(rate=release * complex_pool,
                  per_cycle=[move(1, complex_pool, active), form(1, effector)])
    deliver = cycle(rate=delivery * complex_pool * waiting,
                    per_cycle=[move(1, waiting, receptor), form(1, apo), move(1, complex_pool, resting),
                               form(1, effector), form(1, pi)], publish_extent=True)


waiting, active, effector, bound, resting = (
    cell.stock(cytosol, name, U) for name in (
        "erc_tfrc_apo", "erc_rab15_gtp", "erc_rep15", "erc_rab15_rep15", "rab15_gdp",
    )
)
parts: tuple[Component, ...] = (
    SlowRecycling(sorting=returning1, restraint=crmp2_micall1, waiting=waiting, receptor=tfrc,
                  apo=apo, active=active,
                  effector=effector, complex_pool=bound, resting=resting, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (waiting, active, effector, bound, resting)}
