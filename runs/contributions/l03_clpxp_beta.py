"""R-HSA-9838289 lists ATP5F1B. Treat this as a candidate
client, selecting only exposed beta before ATPAF1 capture. No
assumption of degradation in the assembled head. Use the same
rings and barrels that mediate ALAS1 clearance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_alas1 import clpx, clpp
from runs.contributions.l03_atp5f1b import beta
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class BetaClearance(Component):
    source = (
        "Assume capture at one tenth ATPAF1 demand at unit partners, "
        "one T dissociation, and 1/T maximal processing with 1 U ATP "
        "midpoint. One ATP is a lower bound per committed chain."
    )
    ring: Stock = reads_amount(U)
    barrel: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(0.1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * ring * barrel * chain,
                    per_cycle=[spend(1, ring), spend(1, barrel), move(1, chain, held)])
    retry = cycle(rate=release * held,
                  per_cycle=[form(1, ring), form(1, barrel), move(1, held, chain)])
    destroy = cycle(rate=turnover * held * atp / (1 * U + atp),
                    per_cycle=[form(1, ring), form(1, barrel), move(1, held, retired),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


held = cell.stock(matrix, "clpxp_bound_atp5f1b", U)
retired = cell.stock(matrix, "digested_atp5f1b_equivalents", U)
parts: tuple[Component, ...] = (
    BetaClearance(ring=clpx, barrel=clpp, chain=beta, held=held, retired=retired,
                  atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=beta).named("atp5f1b_access"),
    Access(pool=held).named("clpxp_beta_access"),
)
# Each occupied complex withholds one ring from ALAS2 loading.
# Count one beta per retired equivalent and three per assembled F1.
start: dict[Stock, Quantity] = {held: 0 * U, retired: 0 * U}
