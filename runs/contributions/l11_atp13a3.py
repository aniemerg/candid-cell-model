"""Endosomal putrescine must cross a second boundary to reach SRM.

Supply putrescine outside while varying ATP13A3. Compare competing
surface uptake and spermidine synthesis. Count lumenal substrate with
bath and cytosolic inventories. ATP use tracks the second step only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_mcc import early
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_putrescine import outside, inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalPutrescine(Component):
    source = (
        "Q9H7F0 RHEA:29995 PMID 33310703 mammalian polyamine uptake. "
        "Select the endosomal model, excluding any surface ATP13A3 "
        "cohort. Assume fluid-phase cargo delivery proportional to "
        "Rab5-positive endosome availability at the Sac2 0.5/T scale. "
        "Borrow ATP13A4 1 U ATP midpoint and two turnovers/T at unit "
        "cargo and saturating ATP. Water and protons buffered."
    )
    pump: Stock = reads_amount(U)
    patches: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    delivery = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    enter = flow(source=bath, target=lumen, rate=delivery * patches * bath, publish_total=True)
    release = cycle(rate=activity * pump * lumen * atp / (1 * U + atp),
                    per_cycle=[move(1, lumen, cyt), move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "endosomal_active_atp13a3", U)
lumen = cell.stock(cytosol, "early_endosomal_putrescine", U)
parts: tuple[Component, ...] = (
    EndosomalPutrescine(pump=active, patches=early, bath=outside, lumen=lumen, cyt=inside,
                        atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0.05 * U / T, source="Assume 0.5 U steady pump for 0.5/T initial export hazard at unit ATP."),
    degradation(active, 0.1 / T, source="Borrow ATP13A4 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, lumen: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_atp13a3 = measured_lifetime("ATP13A3", active)
parts = life_atp13a3.renew(parts)
start.update(life_atp13a3.start)
