"""Competing use of shared ER diacyl PE and soluble serine.

R03 Q9BVG9 row 655757, RHEA:27606. PMC12889717 Fig. 1, mammalian
ecPTDSS2 assays support calcium-dependent exchange and inhibition by
free ethanolamine at 2 mM. Use the direction of inhibition only. Assume
permissive calcium, rapid serine delivery and access to ER donor as in
l01_erdj8. Exclude phospholipase activity and alternative head groups.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_asct1 import serine
from runs.contributions.l12_pigg import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeadExchange(Component):
    source = (
        "Q9BVG9 GO:0106245. Match PIGG initial demand at 1 U each. "
        "Assume half activity at 1 U released ethanolamine with no "
        "conversion from concentration. Retain both products during 4 T."
    )
    enzyme: Stock = reads_amount(U)
    pe: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    ps: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    exchange = cycle(
        rate=transfer * enzyme * pe * amino / (1 + inhibition * released),
        per_cycle=[spend(1, pe), spend(1, amino), form(1, ps), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_ptdss2", U)
ps = cell.stock(cytosol, "er_diacyl_ps", U)
ethanolamine = cell.stock(cytosol, "er_released_ethanolamine", U)
route = HeadExchange(enzyme=active, pe=donor, amino=serine, ps=ps, released=ethanolamine)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume steady insertion at unit abundance."),
    degradation(active, 0.1 / T, source="Borrow illustrative 10 T lifetime from PIGG."),
)
# Compare PIGG conversion at fixed positive message and serine inputs with
# and without exchange. Count PS alongside remaining PE, donor consumed by
# PIGG and cumulative phagophore influx. Track only newly released products.
start: dict[Stock, Quantity] = {active: 1 * U, ps: 0 * U, ethanolamine: 0 * U}
