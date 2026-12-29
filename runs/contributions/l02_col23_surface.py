"""R-HSA-2172405. Extend type XXIII release beyond the TGN.

PMID 17627939 supports protected surface collagen and later cleavage
by furin. Model exchange between protected and accessible domains.
Use shared FURIN cycling per PMID 7499343. PMID 21652699 supports
ion-dependent recognition by alpha2beta1. Select locally accessible
shed ectodomains for binding, without assigning adhesive strength or
cell-cell contacts. Other membrane-bound interactions are unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col22a1 import engaged
from runs.contributions.l02_col23a1 import surface, released
from runs.contributions.l06_cdh1_cleavage import furin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateXXIIIRelease(Component):
    source = (
        "Assume 10:1 Golgi to free surface FURIN ratio at exchange "
        "balance, with return in 1 T via implicit endosomes. Use 4:1 "
        "protected to exposed collagen, and l02_col23a1 1 T unit "
        "capture and 3 T residence for three cuts. Match type XXII "
        "contact and 2 T release with buffered cations and water."
    )
    golgi: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    dispatch = parameter(0.1 / T, nonnegative=True)
    retrieval = parameter(1 / T, nonnegative=True)
    expose = parameter(0.25 / T, nonnegative=True)
    shelter = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter((1 / 3) / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    enzyme_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    trimer_access = share(exposed, capacity=limit * exposed, grant=proportional)
    deliver = flow(source=golgi, target=enzyme, rate=dispatch * golgi)
    recycle = flow(source=enzyme, target=golgi, rate=retrieval * enzyme)
    leave = flow(source=protected, target=exposed, rate=expose * protected)
    reenter = flow(source=exposed, target=protected, rate=shelter * exposed)
    bind = cycle(rate=capture * exposed * enzyme,
                 per_cycle=[move(1, exposed, held), spend(1, enzyme)])
    cut = cycle(rate=cleavage * held,
                per_cycle=[move(1, held, product), form(1, enzyme), form(3, stub)], publish_extent=True)
    engage = cycle(rate=association * receptor * product,
                   per_cycle=[move(1, receptor, contact), spend(1, product)])
    detach = cycle(rate=release * contact,
                   per_cycle=[move(1, contact, receptor), form(1, product)])


enzyme, exposed, held, stub, contact = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "surface_furin", "col23a1_nonraft", "col23a1_surface_furin",
        "col23a1_surface_stub", "col23a1_ectodomain_alpha2beta1_talin",
    )
)
route = LateXXIIIRelease(golgi=furin, enzyme=enzyme, protected=surface, exposed=exposed,
                         held=held, product=released, stub=stub, receptor=engaged, contact=contact)
parts: tuple[Component, ...] = (route,)
# Compare type XXII adhesion and Golgi CDH1 processing at varying
# surface exposure. Count surface and held FURIN with the TGN pool.
# Each late release leaves three stubs and one free or bound trimer.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
