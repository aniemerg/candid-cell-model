"""Extend the existing ITGB1BP1 competition to kindlin-2.

R03 O14713 23278-9 (IPI, IDA). PMID 21768292, mouse osteoblasts:
ICAP-1 restricts kindlin-2 recruitment to β1 tails. PMC4828686 supports
direct kindlin-2/actin association. Borrow the direction of competition.
No quantitative affinity transferred. Model just an early pre-talin
cohort, omitting co-occupancy with talin without claiming that the
proteins exclude each other physiologically.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KindlinEngagement(Component):
    source = (
        "Assume kindlin first binds an unoccupied tail then encounters "
        "an accessible filament side without depleting ACTB. Require "
        "detachment from actin before releasing the tail. Match synthetic "
        "ICAP-1 encounter and release scales. Compare with added ICAP-1 "
        "using existing beta1 allocation and the same filament pulse."
    )
    tail: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    attachment = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * tail * free,
                 per_cycle=[spend(1, tail), spend(1, free), form(1, bound)])
    unbind = cycle(rate=off * bound,
                   per_cycle=[spend(1, bound), form(1, tail), form(1, free)])
    attach = flow(source=bound, target=engaged, rate=attachment * bound * tracks)
    detach = flow(source=engaged, target=bound, rate=release * engaged)


free = cell.stock(cytosol, "kindlin2_available", U)
bound = cell.stock(cytosol, "kindlin2_beta1", U)
engaged = cell.stock(cytosol, "kindlin2_beta1_actin", U)
recruitment = KindlinEngagement(tail=tail, free=free, bound=bound, engaged=engaged, tracks=filament)
parts: tuple[Component, ...] = (
    recruitment,
    # Available kindlin-2 is spent by this recruitment, by the second
    # cohort in l02_fermt2 and by the SMURF1 ubiquitination of
    # l12_smurf1_kindlin (PMID 28408404), so its owner carries the one
    # allocation policy for it.
    Access(pool=free).named("kindlin2_available_access"),
)
# Add a conserved kindlin cohort. Count bound + engaged in the tail balance.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, engaged: 0 * U}
