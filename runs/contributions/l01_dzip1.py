"""Compare satellite delivery to the existing NPHP5 gate at matched
assembled BBSome and varying mobile PLK1. Each held unit competes
with OFD1 and C2CD3 for one PCM1 site and retains one DZIP1 and one
BBSome. PLK1 releases the coat back to the pregate pool, retaining
one phosphate on DZIP1. No change to the direct approach route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_bbsome import assembled
from runs.contributions.l01_gravin import free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_nphp5 import waiting
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteCoat(Component):
    source = (
        "PMID 27979967, Dzip1-dependent BBSome localization in G0 "
        "and PLK1-dependent complex loss in G2. Transfer one effective "
        "mark to human DZIP1 without assigning a residue. Assume pooled "
        "assembly at 1 T with unit partners, handoff at l01_lztfl1 "
        "approach rate, phosphorylation at l01_gravin transfer scale. "
        "Take loss of satellite affinity as complete during this pulse."
    )
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    gate: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    exits = share(held, capacity=ceiling * held, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=capture * adaptor * coat * site,
                     per_cycle=[move(1, coat, held), spend(1, adaptor), spend(1, site)])
    deliver = cycle(rate=transit * held,
                    per_cycle=[move(1, held, gate), form(1, adaptor), form(1, site)], publish_extent=True)
    disperse = cycle(rate=transfer * kinase * held * atp,
                     per_cycle=[move(1, held, coat), form(1, released), form(1, site),
                                move(1, atp, adp)], publish_extent=True)


adaptor = cell.stock(cytosol, "available_dzip1", U)
held = cell.stock(cytosol, "pcm1_dzip1_bbsome", U)
released = cell.stock(cytosol, "plk1_marked_dzip1", U)
parts: tuple[Component, ...] = (
    SatelliteCoat(adaptor=adaptor, coat=assembled, site=slots, held=held, gate=waiting,
                  kinase=free, released=released, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, held, released)}
