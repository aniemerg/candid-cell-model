"""Compare a RAC1-GTP pulse with and without available WAVE partners.
A successful switch frees the MAP1B cap and FMRP, retaining CYFIP1
in WRC. Count the intermediate toward RAC1, CYFIP1 and WAVE totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_cap import blocked, cap
from runs.contributions.l11_armus import rac
from runs.contributions.l12_rac3 import wrc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldSwitch(Component):
    source = (
        "Q7L576 and PMID 24050404: neuronal signaling shifts CYFIP1 "
        "from eIF4E repression to WRC with active Rac1. Assume one "
        "RAC1-GTP encounter and one available WAVE1 partner set per "
        "productive displacement, 1 T at unit inputs and 2 T residence "
        "as in l12_rac3. Release RAC1 still GTP-bound. Use 2/T access "
        "for ordinary dissociation versus displacement. Separate released "
        "FMRP from the l04_fxr cohort. Omit reverse partition and protein "
        "turnover during this pulse. No use of hepatocyte lifetimes."
    )
    blocked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    fmrp: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(blocked, capacity=ceiling * blocked, grant=proportional)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    switch = cycle(rate=encounter * blocked * active * partners,
                   per_cycle=[move(1, blocked, released), spend(1, active), spend(1, partners),
                              form(1, fmrp), form(1, occupied)], publish_extent=True)
    detach = cycle(rate=off * occupied,
                   per_cycle=[move(1, occupied, assembled), form(1, active)])


partners = cell.stock(cytosol, "wave1_sets_without_cyfip1", U)
released = cell.stock(cytosol, "fmrp_released_from_cyfip1", U)
bound = cell.stock(cytosol, "rac1_gtp_wave1_cyfip1", U)
switch = ScaffoldSwitch(blocked=blocked, released=cap, fmrp=released, active=rac,
                        partners=partners, occupied=bound, assembled=wrc)
parts: tuple[Component, ...] = (switch,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partners, released, bound)}
