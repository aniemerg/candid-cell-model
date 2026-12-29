"""Optional late-endosomal MPR vesicles entering the common TGN SNARE queue.

Supply mobile vesicles and free RHOBTB3. Compare PHETA1 delivery and MPR
arrival with ATPase activity off. Mobile + docked + stripped + returned
counts receptor carriers, with one preloaded Rab9 retained per carrier.
Free plus docked counts enzyme. One TIP47 unit is retained on each mobile
or docked unit until released during stripping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap5 import Arrival, ready, cis
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab9Capture(Component):
    source = (
        "Reactome R-HSA-6814675. PMID 19490898 reports Rab9 interaction "
        "and ATP hydrolysis by RhoBTB3. Test the proposed TIP47 release "
        "step before fusion. Assume preloaded Rab9-GTP, one ATP per "
        "release, buffered water, stable docked enzyme and no further "
        "Rab9 cycle over the pulse. Match other TGN tethers at unit "
        "inputs with 1 T capture and processing, 2 T mean spontaneous "
        "residence and 2/T access ceiling covering both demands."
    )
    free: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    tip47: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    choice = share(docked, capacity=ceiling * docked, grant=proportional)
    dock = cycle(rate=binding * free * mobile,
                 per_cycle=[move(1, mobile, docked), spend(1, free)])
    escape = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, mobile), form(1, free)])
    strip = cycle(rate=activity * docked * atp,
                  per_cycle=[move(1, docked, stripped), form(1, free), form(1, tip47),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "tgn_free_rhobtb3", U)
tip47 = cell.stock(cytosol, "released_tip47", U)
mobile, docked, stripped, returned = (
    cell.stock(cytosol, "rab9_mpr_" + state, U)
    for state in ("mobile", "rhobtb3_bound", "uncoated", "tgn")
)
route = Rab9Capture(free=free, mobile=mobile, docked=docked, stripped=stripped,
                    tip47=tip47, atp=atp_c, adp=adp_c, pi=phosphate_c)
delivery = Arrival(mobile=stripped, ready=ready, cis=cis, arrived=returned).named("rab9_mpr_delivery")
supply = synthesis(free, 0 * U / T, source="Optional initial enzyme cohort only.")
loss = degradation(free, 0.1 / T, source="Assume mean 10 T lifetime of free enzyme.")
parts: tuple[Component, ...] = (route, delivery, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, tip47, mobile, docked, stripped, returned)}
