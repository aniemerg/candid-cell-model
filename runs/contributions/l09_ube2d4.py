"""A conditional K48 tetramer-to-pentamer cycle.

Q9Y2X8. PMID 20061386 supports E2-directed linkage preferences
in vitro without E3. Isolate one possible K48 addition. Extension
of the free MINDY2 tetramer by nuclear UBE2D4 is an illustrative
acceptor and localization assumption. No claim of exclusive linkage
or physiological chain synthesis without a ligase. Keep this E2
distinct from cytosolic UBE2D1/2/3 at PEX5L.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_ube2a as rad, l09_mindy2 as chain
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class K48Addition(Component):
    source = (
        "Assume transfer at 1/(U T), matching MINDY2 first-cut "
        "kinetics at unit input. Retain the four existing ubiquitins "
        "and add one charged donor. No additional ATP at transfer."
    )
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    penta: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(rate=activity * charged * tetra,
                   per_cycle=[move(1, charged, free), move(1, tetra, penta)], publish_extent=True)


free = cell.stock(nucleus, "free_ube2d4", U)
charged = cell.stock(nucleus, "charged_ube2d4", U)
charge = rad.RAD6Charging(e1=rad.e1, free=free, ub=rad.ubiquitin, atp=rad.atp_c,
                          charged=charged, amp=rad.amp, ppi=rad.ppi).named("charge_ube2d4")
addition = K48Addition(charged=charged, free=free, tetra=chain.tetra, penta=chain.penta)
parts: tuple[Component, ...] = (
    charge, addition, Access(pool=free).named("ube2d4_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear pulse only."),
    degradation(free, 0.1 / T, source="Borrow 10 T idle UBE2D1 lifetime."),
)
# Compare MINDY2 cuts and ATP use under a pentamer pulse. Count
# 5*penta + 4*tetra + charged + free ubiquitin including other sinks.
start: dict[Stock, Quantity] = {free: 0 * U, charged: 0 * U}
