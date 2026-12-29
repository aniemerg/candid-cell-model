"""Q15013 and Q13257. PMIDs 12456649, 18022368 support closed
MAD2 recognition. PMID 25092294 demonstrates TRIP13-dependent
disassembly of CDC20:MAD2 in HeLa extracts. Limit the reaction to
the soluble pair before MCC assembly in the mitotic cytosol.

p31 capture competes with BUBR1:BUB3 recruitment. Reopened MAD2
and released CDC20 return to MAD1-dependent closure. Follow the
effect on APC/C availability for securin tagging.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mad1l1 import substrate, cdc20
from runs.contributions.l08_mad2l1 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mad2Opening(Component):
    source = (
        "Assume one p31 per closed MAD2 and one ATP equivalent per "
        "productive reset as a lower bound for hexamer processing. "
        "Use the MCC 1 T unit-input scale at each step. Water buffered."
    )
    adapter: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    remodel = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * closed * adapter,
                 per_cycle=[move(1, closed, bound), spend(1, adapter)], publish_extent=True)
    release = cycle(rate=remodel * motor * bound * atp,
                    per_cycle=[move(1, bound, opened), form(1, free), form(1, adapter),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


p31 = cell.stock(cytosol, "mitotic_mad2l1bp", U)
bound = cell.stock(cytosol, "p31_closed_mad2_cdc20", U)
motor = cell.stock(cytosol, "active_trip13_hexamer", U)
route = Mad2Opening(adapter=p31, closed=pair, bound=bound, motor=motor, opened=substrate,
                    free=cdc20, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=pair).named("mad2_cdc20_access"),
    synthesis(motor, 0.1 * U / T, source="Assume balanced active assembly at 1 U."),
    degradation(motor, 0.1 / T, source="Assume 10 T lifetime as for the MAD1 template."),
)
# Pulse conserved p31. Count bound in MAD2, p31 and CDC20 balances.
start: dict[Stock, Quantity] = {p31: 0 * U, bound: 0 * U, motor: 1 * U}
