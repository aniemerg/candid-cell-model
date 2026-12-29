"""R-HSA-5620921. Compare periciliary arrival and pigment with or without
FIP3 at fixed Golgi opsin. Add sorted and carrier to the existing cargo
balance. The original direct delivery remains an unresolved bypass.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l12_spata7 import golgi, inner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RodSorting(Component):
    source = (
        "PMID 25673879, vertebrate photoreceptors and ciliary receptor "
        "trafficking. Use Rab11A, distinct from endosomal Rab11B. Begin "
        "with targeting-competent ASAP1, upstream Arf4 processing implicit. "
        "Assume one effective binding unit each. FIP3 recruitment releases "
        "direct cargo contact but keeps opsin on the same carrier. Lump "
        "Rabin8/Rab8 transport and rapid factor recycling into arrival. "
        "Assume a single short pulse with buffered Rab nucleotide state."
    )
    cargo: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    fip: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    # Borrow SPATA7 encounter and release, and COPII surface delay. At
    # unit partners assume commitment as fast as capture and allow both
    # competing exit requests up to twice that nominal rate.
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    commitment = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo_access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    sorting_access = share(sorted_pool, capacity=ceiling * sorted_pool, grant=proportional)
    sort = cycle(rate=capture * cargo * scaffold,
                 per_cycle=[move(1, cargo, sorted_pool), spend(1, scaffold)])
    abort = cycle(rate=release * sorted_pool,
                  per_cycle=[move(1, sorted_pool, cargo), form(1, scaffold)])
    commit = cycle(rate=commitment * sorted_pool * fip * rab,
                   per_cycle=[move(1, sorted_pool, carrier), spend(1, fip), spend(1, rab)])
    arrive = cycle(rate=transit * carrier,
                   per_cycle=[move(1, carrier, delivered), form(1, scaffold),
                              form(1, fip), form(1, rab)], publish_extent=True)


asap, sorted_pool, fip, rab, carrier = (
    cell.stock(cytosol, name, U) for name in (
        "targeting_asap1", "golgi_opsin_asap1", "rab11fip3_available",
        "targeting_rab11a_gtp", "opsin_asap1_fip3_rab11a_carrier",
    )
)
parts: tuple[Component, ...] = (
    RodSorting(cargo=golgi, scaffold=asap, sorted_pool=sorted_pool,
               fip=fip, rab=rab, carrier=carrier, delivered=inner),
)
# Added rod-specific targeting machinery only.
start: dict[Stock, Quantity] = {s: 0 * U for s in (asap, sorted_pool, fip, rab, carrier)}
