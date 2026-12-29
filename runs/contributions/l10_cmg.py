"""Optional cycling nucleus with finite counts of loaded helicase and sites.

Count individual fork equivalents, two possible forks per licensed origin.
Compare equal loaded MCM and dCTP pulses with less CDC45. Follow dCTP
remaining for DCTPP1 and the dCMP deaminase sensor. One dCTP equivalent
moves into the tracked product per represented cytidine addition. Other
bases are outside this tracer balance. No genome length or timing inferred.
Assume rapid nucleocytosolic metabolite exchange, buffered Mg and protons.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_dctd import dctp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class ForkActivation(Component):
    source = (
        "CPX-4526 roster and Description (ECO:0005547 inferred), plus "
        "PMID 22474384 human CMG and polymerase epsilon. Assume one loaded "
        "MCM set, CDC45 and GINS per active fork with immediate recruitment "
        "of available polymerase. Lump activation steps into a synthetic "
        "1 T mean wait at unit partner amounts."
    )
    loaded: Stock = reads_amount(U)
    cdc45: Stock = reads_amount(U)
    gins: Stock = reads_amount(U)
    fork: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=association * loaded * cdc45 * gins,
        per_cycle=[spend(1, loaded), spend(1, cdc45), spend(1, gins), form(1, fork)],
        publish_extent=True,
    )


class ForkDemand(Component):
    source = (
        "PMID 22474384 motivates coupled helicase and polymerase demand. "
        "Assume one ATP cost per represented site, excluding other work. "
        "Assume low availability kinetics with one addition per T at unit "
        "inputs and at most two dCTP pools per T shared with hydrolysis."
    )
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    copied: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    advance = cycle(
        rate=turnover * (active + marked) * pending * substrate * atp,
        per_cycle=[spend(1, pending), form(1, copied), spend(1, substrate), form(1, released),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


mcm, cdc45, gins, active, pending, copied = (
    cell.stock(nucleus, name, U) for name in (
        "loaded_mcm2_7", "free_cdc45", "free_gins", "assembled_cmg",
        "pending_cytidine_sites", "incorporated_cytidine_sites",
    )
)
# ETAA1-dependent MCM2 phosphorylation records a state, with no assumed
# change in fork speed. Both populations retain the same CMG subunits.
marked = cell.stock(nucleus, "cmg_phosphorylated_mcm2", U)
assembly = ForkActivation(loaded=mcm, cdc45=cdc45, gins=gins, fork=active)
demand = ForkDemand(
    active=active, marked=marked, pending=pending, copied=copied, substrate=dctp, released=ppi,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
# Lumped activation here and Treslin-dependent firing in l10_ticrr both
# draw on loaded MCM, CDC45 and GINS.
parts: tuple[Component, ...] = (
    assembly, demand,
    Access(pool=mcm).named("loaded_mcm2_7_access"),
    Access(pool=cdc45).named("free_cdc45_access"),
    Access(pool=gins).named("free_gins_access"),
)
# No cycling cohort selected by default. Add loaded MCM and pending sites
# for a pulse. Hold subunit totals fixed before replacement or termination.
start: dict[Stock, Quantity] = {
    mcm: 0 * U, cdc45: 1 * U, gins: 1 * U, active: 0 * U, marked: 0 * U, pending: 0 * U, copied: 0 * U,
}
