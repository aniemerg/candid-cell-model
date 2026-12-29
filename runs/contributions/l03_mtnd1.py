"""P03886 inner membrane ND1. PMC3412381 human fibroblasts:
early assembly defects shortened new ND1 half-life about fourfold,
and AFG3L2 depletion restored labeling. Restrict susceptibility to
the unassembled pool before NDUFS2-dependent incorporation. Keep
RHEA:29091 at assembled complex I in l10_complex_i.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_afg3l2 import active, precursor
from runs.contributions.l03_trmt61b import nd1_protein
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ND1Removal(Component):
    source = (
        "Assume fast capture of exposed ND1, reduced by MRPL32 "
        "occupancy with illustrative unit midpoint. Use dilute ND1 "
        "regime and borrow AFG3L2 processing scale and minimum one "
        "ATP budget. The measured half-life ratio includes assembly "
        "protection and cannot set free substrate turnover directly."
    )
    protease: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(
        rate=activity * protease * exposed * atp / (1 * U + atp)
             * (1 * U) / (1 * U + competitor),
        per_cycle=[move(1, exposed, retired), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


retired = cell.stock(matrix, "degraded_nd1_equivalents", U)
route = ND1Removal(protease=active, competitor=precursor, exposed=nd1_protein, retired=retired,
                   atp=atp_m, adp=adp_m, pi=phosphate)
# With equal translation compare immediate and delayed Q module supply.
# Newly made ND1 = residual + retired + cumulative incorporations.
parts: tuple[Component, ...] = (route, Access(pool=nd1_protein).named("new_nd1_access"))
start: dict[Stock, Quantity] = {retired: 0 * U}
