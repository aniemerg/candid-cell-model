"""PMID 32073997: direct AP4M1-HOOK1 contact and FHF-dependent
perinuclear AP4/ATG9A distribution. At equal ATG9A vary accessible
HOOK1 and compare RUSC2 delivery and BICD2 motor availability. Use
the HOOK1 form of FHF. Count one AP4 and ATG9A in each selected and
returning unit, plus one FHF, dynein and dynactin during return.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_fhf import adaptor, dynein, dynactin, atp_c, adp_c
from runs.contributions.l11_rusc2 import selected, tgn, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoatReturn(Component):
    source = (
        "Test dynein-driven retention while AP4 remains accessible on "
        "nascent carriers. Assume intact tracks and return to the sortable "
        "perinuclear pool, with coat release. Borrow FHF recruitment "
        "1/(U³ T), delivery 1/(U T) and one ATP equivalent per trip. "
        "Fraction is the assumed HOOK1 share of exchangeable FHF."
    )
    coated: Stock = reads_amount(U)
    fhf: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    fraction = parameter(1, within=(0, 1))
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * fraction * coated * fhf * motor * scaffold,
                 per_cycle=[move(1, coated, returning), spend(1, fhf), spend(1, motor), spend(1, scaffold)])
    unload = cycle(rate=delivery * returning * atp, publish_extent=True,
                   per_cycle=[move(1, returning, cargo), form(1, coat), form(1, fhf),
                              form(1, motor), form(1, scaffold), move(1, atp, adp), form(1, pi)])


returning = cell.stock(cytosol, "ap4_atg9a_hook1_dynein_dynactin", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("coated_atg9a_access"),
    CoatReturn(coated=selected, fhf=adaptor, motor=dynein, scaffold=dynactin, returning=returning,
               cargo=tgn, coat=free, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {returning: 0 * U}
