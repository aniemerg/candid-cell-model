"""R-HSA-5620921. Compare periciliary arrival and pigment with or without
FIP3 at fixed Golgi opsin. Add sorted, carrier, primed, captured, budded and tethered to the cargo
balance. The original direct delivery remains an unresolved bypass.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l12_spata7 import golgi, inner
from runs.contributions.l08_rabin8 import resting, active
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions import l11_exocyst as ex
from runs.protein_turnover import synthesis, degradation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RodSorting(Component):
    source = (
        "PMID 25673879, vertebrate photoreceptors and ciliary receptor "
        "trafficking. Use Rab11A, distinct from endosomal Rab11B. Begin "
        "with targeting-competent ASAP1, after Arf4 hydrolysis. "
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
    release = parameter(0.25 / T, nonnegative=True)
    commitment = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo_access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    sorting_access = share(sorted_pool, capacity=ceiling * sorted_pool, grant=proportional)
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
        "carrier. R-HSA-5623519 and PMID 22983554 support Rab8 capture. "
        "Assume GDP-Rab8A docks reversibly before nucleotide exchange "
        "and budding, with the same encounter and escape as RAB3IP. "
        "Retain GEF and GTP-Rab8A until arrival. Reuse shared Rab8A "
        "and its free-state hydrolysis. Distinguish TGN RAB3IP from the "
        "basal body pool. Borrow l08_rabin8 exchange. R-HSA-5623524, "
        "PMID 22433857 supports activated Rabin8 binding Sec15. Assume "
        "shared EXOC6B complexes can serve this role after Rab8 loading. "
        "Use the shared generic surface SNARE capacity as a proxy for "
        "periciliary fusion with immediate Rab and scaffold release. "
        "Use reversible 1 T recruitment and twice unit throughput ceiling."
    )
    platform: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    exocyst: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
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
    exchange = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    gef_access = share(gef, capacity=ceiling * gef, grant=proportional)
    rab_access = share(off, capacity=ceiling * off, grant=proportional)
    ready_access = share(ready, capacity=ceiling * ready, grant=proportional)
    captured_access = share(captured, capacity=ceiling * captured, grant=proportional)
    recruit = cycle(rate=docking * platform * gef,
                    per_cycle=[move(1, platform, ready), spend(1, gef)])
    leave = cycle(rate=release * ready,
                  per_cycle=[move(1, ready, platform), form(1, gef)])
    capture = cycle(rate=docking * ready * off,
                    per_cycle=[move(1, ready, captured), spend(1, off)], publish_extent=True)
    escape = cycle(rate=release * captured,
                   per_cycle=[move(1, captured, ready), form(1, off)])
    bud = cycle(rate=exchange * captured * donor,
                per_cycle=[move(1, captured, vesicle), move(1, donor, displaced)],
                publish_extent=True)
    tether = cycle(rate=ex.delivery.capture * vesicle * exocyst,
                   per_cycle=[move(1, vesicle, tethered), spend(1, exocyst)], publish_extent=True)
    arrive = cycle(rate=ex.delivery.pairing * tethered * snare,
                   per_cycle=[move(1, tethered, delivered), move(1, snare, cis),
                              form(1, exocyst), form(1, scaffold), form(1, fip),
                              form(1, rab), form(1, gef), form(1, on)], publish_extent=True)


# A primed site retains one GEF. Each bud also carries one GTP-bound Rab8A.
# Compare PKD2 delivery at fixed GDP-Rab8A with and without TGN GEF.
gef = cell.stock(cytosol, "tgn_active_rab3ip", U)
primed = cell.stock(cytosol, "opsin_carrier_rab3ip", U)
captured = cell.stock(cytosol, "opsin_carrier_rab3ip_rab8a_gdp", U)
budded = cell.stock(cytosol, "opsin_vesicle_rab3ip_rab8a_gtp", U)
tethered = cell.stock(cytosol, "opsin_vesicle_rab3ip_rab8a_exocyst", U)
parts: tuple[Component, ...] = sorting_parts + (
    RodBudding(platform=carrier, gef=gef, ready=primed, captured=captured, vesicle=budded,
               exocyst=ex.free, tethered=tethered, snare=ex.ready, cis=ex.cis,
               off=resting, on=active, donor=gtp, displaced=gdp, scaffold=asap,
               fip=fip, rab=rab, delivered=inner),
    synthesis(gef, 0 * U / T, source="Optional rod pulse without sustained TGN delivery."),
    degradation(gef, 0.1 / T, source="Borrow basal RAB3IP 10 T lifetime for free GEF."),
)
start.update({s: 0 * U for s in (gef, primed, captured, budded, tethered)})
