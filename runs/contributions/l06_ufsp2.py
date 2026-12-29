"""Compare UBA5 charging and 60S reservation at matched UFM1 input.
Count UFM1 free, on E1, on E2 and on either modified ribosome state.
Each returned 60S leaves the added ER cohort permanently.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_ufc1 import modified, ufm1
from runs.contributions.l05_processome import spare
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SubunitRecovery(Component):
    source = (
        "Q9NUQ7 PMID 31595041 and 38383785 ER ribosome recycling. "
        "Assume release of modified uL24-bearing particles from Sec61 "
        "before UFSP2 cleavage. Count one UFM1 per RPL26 as in l09_ufc1. "
        "Assume 1/T detachment and 1/(U T) cleavage, rapid removal of "
        "remaining factors, permissive ER anchoring and buffered water."
    )
    modified: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    detach = flow(source=modified, target=detached, rate=release * modified, publish_total=True)
    cleave = cycle(rate=activity * enzyme * detached,
                   per_cycle=[move(1, detached, spare), form(1, modifier)], publish_extent=True)


active = cell.stock(cytosol, "er_active_ufsp2", U)
detached = cell.stock(cytosol, "released_ufmylated_60s", U)
parts: tuple[Component, ...] = (
    SubunitRecovery(modified=modified, detached=detached, enzyme=active, modifier=ufm1, spare=spare),
    synthesis(active, 0.1 * U / T, source="Assume steady ER recruitment of 1 U UFSP2."),
    degradation(active, 0.1 / T, source="Borrow UFC1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, detached: 0 * U}
