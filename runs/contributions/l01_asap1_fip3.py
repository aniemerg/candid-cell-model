"""R-HSA-5620921. Compare periciliary arrival and pigment with or without
FIP3 at fixed Golgi opsin. Add sorted, carrier, primed and budded to the existing cargo
balance. The original direct delivery remains an unresolved bypass.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l12_spata7 import golgi, inner
from runs.contributions.l08_rabin8 import resting, active
from runs.contributions.l10_cyclase import gdp, gtp
from runs.protein_turnover import synthesis, degradation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RodSorting(Component):
    source = (
        "PMID 25673879, vertebrate photoreceptors and ciliary receptor "
        "trafficking. Use Rab11A, distinct from endosomal Rab11B. Begin "
        "with targeting-competent ASAP1, upstream Arf4 processing implicit. "
        "Assume one ASAP1 dimer, one FIP3 dimer and one Rab11A. FIP3 recruitment releases "
        "direct cargo contact but keeps opsin on the same carrier. "
        "Assume a single short pulse with buffered Rab11A nucleotide state."
    )
    cargo: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    fip: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    # Borrow SPATA7 encounter and release, and unit partner kinetics. At
    # unit partners assume commitment as fast as capture and allow both
    # competing exit requests up to twice that nominal rate.
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    commitment = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo_access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    sorting_access = share(sorted_pool, capacity=ceiling * sorted_pool, grant=proportional)
    sort = cycle(rate=capture * cargo * scaffold,
                 per_cycle=[move(1, cargo, sorted_pool), spend(1, scaffold)])
    abort = cycle(rate=release * sorted_pool,
                  per_cycle=[move(1, sorted_pool, cargo), form(1, scaffold)])
    commit = cycle(rate=commitment * sorted_pool * fip * rab,
                   per_cycle=[move(1, sorted_pool, carrier), spend(1, fip), spend(1, rab)])


asap, sorted_pool, fip, rab, carrier = (
    cell.stock(cytosol, name, U) for name in (
        "targeting_asap1", "golgi_opsin_asap1", "rab11fip3_available",
        "targeting_rab11a_gtp", "opsin_asap1_fip3_rab11a_carrier",
    )
)
sorting_parts = (
    RodSorting(cargo=golgi, scaffold=asap, sorted_pool=sorted_pool,
               fip=fip, rab=rab, carrier=carrier),
)
# Added rod-specific targeting machinery only.
start: dict[Stock, Quantity] = {s: 0 * U for s in (asap, sorted_pool, fip, rab, carrier)}


class RodBudding(Component):
    source = (
        "R-HSA-5623525, PMID 25673879. Recruit RAB3IP to the Rab11A "
        "carrier, then lump local Rab8A nucleotide exchange and budding. "
        "Retain GEF and GTP-Rab8A until arrival. Reuse shared Rab8A "
        "and its free-state hydrolysis. Distinguish TGN RAB3IP from the "
        "basal body pool. Borrow l08_rabin8 exchange and l11_copii transit. "
        "Use reversible 1 T recruitment and twice unit throughput ceiling."
    )
    platform: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    fip: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    gef_access = share(gef, capacity=ceiling * gef, grant=proportional)
    rab_access = share(off, capacity=ceiling * off, grant=proportional)
    ready_access = share(ready, capacity=ceiling * ready, grant=proportional)
    recruit = cycle(rate=docking * platform * gef,
                    per_cycle=[move(1, platform, ready), spend(1, gef)])
    leave = cycle(rate=release * ready,
                  per_cycle=[move(1, ready, platform), form(1, gef)])
    bud = cycle(rate=exchange * ready * off * donor,
                per_cycle=[move(1, ready, vesicle), spend(1, off), move(1, donor, displaced)],
                publish_extent=True)
    arrive = cycle(rate=transit * vesicle,
                   per_cycle=[move(1, vesicle, delivered), form(1, scaffold), form(1, fip),
                              form(1, rab), form(1, gef), form(1, on)], publish_extent=True)


# A primed site retains one GEF. Each bud also carries one GTP-bound Rab8A.
# Compare PKD2 delivery at fixed GDP-Rab8A with and without TGN GEF.
gef = cell.stock(cytosol, "tgn_active_rab3ip", U)
primed = cell.stock(cytosol, "opsin_carrier_rab3ip", U)
budded = cell.stock(cytosol, "opsin_vesicle_rab3ip_rab8a_gtp", U)
parts: tuple[Component, ...] = sorting_parts + (
    RodBudding(platform=carrier, gef=gef, ready=primed, vesicle=budded,
               off=resting, on=active, donor=gtp, displaced=gdp, scaffold=asap,
               fip=fip, rab=rab, delivered=inner),
    synthesis(gef, 0 * U / T, source="Optional rod pulse without sustained TGN delivery."),
    degradation(gef, 0.1 / T, source="Borrow basal RAB3IP 10 T lifetime for free GEF."),
)
start.update({gef: 0 * U, primed: 0 * U, budded: 0 * U})
