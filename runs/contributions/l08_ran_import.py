"""Interphase replenishment of the finite XPOT Ran-GTP stock.

PMID 7744965 identifies NTF2 by binding to p62 (NUP62). NUP54
contributes through formation of the NUP62/58/54 channel. No direct
NTF2 affinity for isolated NUP54 is inferred. Each recruited channel
adds to the same reference abundance used for XPOT passage.

P62826, RHEA:19669. Hydrolysis remains with the existing export and
GAP reactions. PMIDs 9822603 and 9533885 support selective Ran-GDP
import by NTF2. Model one available binding site per transported Ran
on dimeric NTF2, pooling unoccupied sites. Vary sites at equal nuclear
RCC1 and cytosolic Ran-GDP and follow XPOT cargo release. Keep exposed
postmitotic RCC1 off for the interphase comparison.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l08_nup62 import channel, route as pore_assembly
from runs.contributions.l08_ran_fusion import ran
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RanReplenishment(Component):
    source = (
        "Combine capture and pore transit into one 1 T step at unit "
        "carrier. Assume RCC1 drives release after rapid dissociation, "
        "free nucleotides equilibrate across pores and NTF2 promptly "
        "returns. Borrow l08_rcc1 net exchange scale. Stable carrier "
        "sites during pulse. Two unit Ran-GDP requests allowed per T."
    )
    channels: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    rcc1: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    uptake = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(spent, capacity=ceiling * spent, grant=proportional)
    # Low occupancy approximation. One imported Ran holds one NTF2
    # site until exchange, so faster transit can deplete free sites.
    _scale = (channels + pore_assembly.background) / pore_assembly.background
    enter = cycle(rate=uptake * sites * spent * _scale,
                  per_cycle=[spend(1, sites), move(1, spent, imported)], publish_extent=True)
    reload = cycle(rate=exchange * rcc1 * imported * donor,
                   per_cycle=[move(1, imported, loaded), form(1, sites), move(1, donor, displaced)],
                   publish_extent=True)


sites = cell.stock(cytosol, "ntf2_free_sites", U)
imported = cell.stock(nucleus, "ntf2_ran_gdp", U)
rcc1 = cell.stock(nucleus, "chromatin_rcc1", U)
route = RanReplenishment(channels=channel, sites=sites, spent=ran, imported=imported, rcc1=rcc1,
                         loaded=ran_gtp, donor=gtp, displaced=gdp)
supply = synthesis(rcc1, 0 * U / T, source="Optional nuclear RCC1 cohort only.")
loss = degradation(rcc1, 0.1 / T, source="Borrow postmitotic RCC1 10 T active lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Count imported once each in Ran and site totals and as one bound GDP.
start: dict[Stock, Quantity] = {sites: 0 * U, imported: 0 * U, rcc1: 0 * U}
