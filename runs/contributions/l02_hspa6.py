"""A supplied compatible client pulse competes with motor ATP demand.

R03 P17066 185881 (cytosol IDA), 185857 (ATP hydrolysis IEA),
185871 (response to unfolded protein IEA). Hageman et al., PMID 21231916:
purified HSPA6 assisted reactivation of unfolded p53 but not luciferase.
Keep a separate compatible cohort and count releases without assuming
productive refolding, generic HSPA8 substitution or ER sensing.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HspaSixCycle(Component):
    source = (
        "Assume one ATP hydrolysis per capture with implicit Pi and "
        "cochaperones. Borrow l10_refolding encounter scale at 1 U enzyme. "
        "Assume 1 T residence including nucleotide exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[spend(1, enzyme), spend(1, substrate), spend(1, atp),
                   form(1, held), form(1, adp)], publish_extent=True,
    )
    finish = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, enzyme), form(1, released)])


free = cell.stock(cytosol, "active_hspa6", U)
clients = cell.stock(cytosol, "hspa6_compatible_clients", U)
held = cell.stock(cytosol, "hspa6_bound_clients", U)
released = cell.stock(cytosol, "hspa6_released_clients", U)
handling = HspaSixCycle(enzyme=free, substrate=clients, held=held, released=released,
                       atp=atp_c, adp=adp_c)
supply = synthesis(free, 0 * U / T, source="Optional induced supply. No added induction by default.")
loss = degradation(free, 0.1 / T, source="Assumed 10 T mean lifetime while free.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (handling, supply, loss,
    SharedDraw(pool=free).named("cytosol_active_hspa6_shared_draw"))
# No added pulse. Basal abundance remains unknown.
start: dict[Stock, Quantity] = {free: 0 * U, clients: 0 * U, held: 0 * U, released: 0 * U}
