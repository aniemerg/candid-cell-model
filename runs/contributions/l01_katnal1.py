"""Competing KATNAL1 and KATNA1 extraction from the same finite lattice.

Compare repair and new ends at equal initial positions and matched
KATNA1 with or without KATNAL1. Bound positions remain on polymer
until extraction. Count free, occupied, gap, repaired and half the end
count in the original site total. Both enzymes return dimers through
one common soluble pool and use the same subsequent repair rule.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_katanin import positions, gap
from runs.contributions.l06_ift74 import soluble, polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class KataninLikeCapture(Component):
    source = (
        "Q9BW62, PMID 26929214. Select active KATNAL1 with regulatory "
        "partners implicit. Assume 1 T docking at unit sites, 2 T dwell "
        "before abort, 2/T access limits and the KATNA1 effective work "
        "unit of one ATP per dimer. Active occupancy holds local access "
        "without moving tubulin until the extraction event."
    )
    enzyme: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    site_access = share(sites, capacity=ceiling * sites, grant=proportional)
    bound_access = share(bound, capacity=ceiling * bound, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    abort = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * enzyme * sites,
                 per_cycle=[move(1, sites, bound), spend(1, enzyme)])
    release = cycle(rate=abort * bound,
                    per_cycle=[move(1, bound, sites), form(1, enzyme)])
    extract = cycle(
        rate=turnover * bound * lattice * atp,
        per_cycle=[move(1, bound, gap), form(1, enzyme), move(1, lattice, mobile),
                   move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "available_katnal1_rings", U)
bound = cell.stock(cytosol, "katnal1_lattice_sites", U)
route = KataninLikeCapture(enzyme=active, sites=positions, bound=bound, gap=gap, lattice=polymer,
                           mobile=soluble, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional active KATNAL1 pulse."),
    degradation(active, 0.05 / T, source="Match KATNA1 lifetime for free rings."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
