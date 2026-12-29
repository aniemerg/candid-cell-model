"""Q14574-1, PMID 7983064. Desmocollin binding stabilizes
plakoglobin. Assume one JUP per available long DSC3a tail in basal
keratinocytes. Use the free cytosolic pool that also loads pro-CDH1
and enters the nucleus. Assume available opposing desmoglein and
desmoplakin. Treat adherent plaque formation as a single calcium-
dependent encounter without depleting the external bath.

At fixed JUP compare nuclear entry, pro-CDH1 occupancy and accessible
keratin across surface DSC3a pulses. Plaque and tether each hold one
DSC3a and one JUP. Tether retains one existing keratin contact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_procdh1 import gamma
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DesmocollinThree(Component):
    source = __doc__
    surface: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    jup: Stock = reads_amount(U)
    plaque: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    # Borrow DSC2 reference unit formation and 2.5 T dwell, adding
    # explicit JUP dependence. DSC2 owns keratin site allocation.
    ceiling = parameter(2 / T, nonnegative=True)
    partition = share(jup, capacity=ceiling * jup, grant=proportional)
    exits = share(plaque, capacity=ceiling * plaque, grant=proportional)
    form_plaque = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    assemble = cycle(rate=form_plaque * surface * calcium * jup,
                     per_cycle=[move(1, surface, plaque), spend(1, jup)], publish_extent=True)
    disband = cycle(rate=release * plaque, per_cycle=[move(1, plaque, surface), form(1, jup)])
    anchor = cycle(rate=capture * plaque * contact, per_cycle=[move(1, plaque, attached), spend(1, contact)],
                   publish_extent=True)
    detach = cycle(rate=release * attached, per_cycle=[move(1, attached, plaque), form(1, contact)])


surface = cell.stock(cytosol, "surface_dsc3a", U)
plaque = cell.stock(cytosol, "dsc3a_jup_plaque", U)
attached = cell.stock(cytosol, "dsc3a_jup_keratin", U)
parts: tuple[Component, ...] = (
    DesmocollinThree(surface=surface, calcium=bath, jup=gamma, plaque=plaque, contact=accessible, attached=attached),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, plaque, attached)}
