"""Compare GBF1 docking with equal GDP-RAB1B and varying TRAPPII.

Count ready and ternary complexes as protected GTP-RAB1B. Include GDP
bound to inactive RAB1B in nucleotide totals. During the pulse count
new chains and loss only in the unloaded pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gbf1 import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabRenewal(Component):
    source = (
        "Q9H0U4 RHEA:19669 PMID 9437002. Human TRAPPII mant-GDP "
        "exchange on Rab1, doi:10.1038/s42003-020-01459-2, about "
        "2000 M^-1 s^-1. Extrapolate family activity to Golgi RAB1B. "
        "No concentration or time mapping. Assume sequential GDP release "
        "and GTP capture at unit-input 1/T as for GBF1 exchange, with "
        "rapid membrane retention. Free GTP form hydrolyzes in 5 T on "
        "average. Bound forms retain nucleotide. Assume access to two "
        "free pools/T, buffered solvent and no GDP rebinding."
    )
    gef: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    docking = share(active, capacity=ceiling * active, grant=proportional)
    access = share(empty, capacity=ceiling * empty, grant=proportional)
    hydrolysis = parameter(0.2 / T, nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, inactive), form(1, pi)])
    unload = cycle(rate=release * gef * inactive,
                   per_cycle=[move(1, inactive, empty), form(1, displaced)])
    load = cycle(rate=binding * empty * donor,
                 per_cycle=[move(1, empty, active), spend(1, donor)], publish_extent=True)


gef = cell.stock(cytosol, "golgi_active_trappii", U)
inactive = cell.stock(cytosol, "golgi_rab1b_gdp", U)
empty = cell.stock(cytosol, "golgi_rab1b_empty", U)
route = RabRenewal(gef=gef, active=rab, inactive=inactive, empty=empty, donor=gtp, displaced=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(gef, 0.05 * U / T, source="Effective assembly balancing loss at unit stock."),
    degradation(gef, 0.05 / T, source="Illustrative 20 T lifetime."),
    synthesis(empty, 0 * U / T, source="Follow the preloaded RAB1B pulse."),
    degradation(empty, 0.1 / T, source="Assume GBF1 lifetime scale for free nucleotide-poor chain."),
)
start: dict[Stock, Quantity] = {gef: 1 * U, inactive: 0 * U, empty: 0 * U}
