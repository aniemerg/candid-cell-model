"""Conditional long intersectin cohort at endocytic pits. Compare
SNX9-bound N-WASP, CDC42 loading and Arp2/3 recruitment at equal
pit N-WASP and varying ITSN1-L. Track each complex as one N-WASP
and one GEF. The existing CDC42 route owns downstream branch flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_snx9 import wasl
from runs.contributions.l11_fgd5 import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntersectinExchange(Component):
    source = (
        "Q15811, PMID 11584276, long intersectin DH-dependent CDC42 "
        "exchange and coupling to N-WASP in cultured cells. Assume a "
        "pit-localized competent complex at 1:1 and negligible exchange "
        "by free protein. Borrow SNX9 capture and release, alpha-PIX "
        "unit exchange with buffered nucleotides as in l11_fgd5. Ignore "
        "turnover in complex. Exclude the short scaffold isoform."
    )
    free: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * free * partner, per_cycle=[move(1, free, bound), spend(1, partner)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, free), form(1, partner)])
    load = flow(source=inactive, target=active, rate=activity * bound * inactive, publish_total=True)


free = cell.stock(cytosol, "pit_available_itsn1_long", U)
bound = cell.stock(cytosol, "pit_itsn1_long_wasl", U)
parts: tuple[Component, ...] = (
    IntersectinExchange(free=free, partner=wasl, bound=bound, inactive=gdp, active=gtp),
    synthesis(free, 0 * U / T, source="Optional long intersectin supply."),
    degradation(free, 0.1 / T, source="Borrow FGD5 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
