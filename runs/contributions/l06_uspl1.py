"""Q5W0Q7 PMID 22878415. Compare RXRA marking and E1 demand
at fixed SUMO3 and varied Cajal body-accessible USPL1. Count
two SUMO3 per dimer, one UBC9 released on ligation and neither
extra ATP nor UBC9 on cleavage. No inference of global SUMO
changes or effects on the independent scaffolding function.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_sumo3 import charged, free, mature
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DimerExchange(Component):
    source = (
        "PMID 11451954 UBC9-dependent SUMO3 chains. PMC3463963 "
        "Fig 2 USPL1 catalytic fragment cleavage of SUMO3 chains. "
        "Approximate an accessible short-chain subset by free dimers "
        "and assume nuclear exchange. Borrow 0.5/T unit donor "
        "hazard from RXRA and 1/T unit cleavage from SENP1. "
        "Only the isopeptide linkage is hydrolyzed. Buffer water."
    )
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(rate=transfer * donor * monomer,
                   per_cycle=[move(1, donor, released), move(1, monomer, dimer)], publish_extent=True)
    split = cycle(rate=removal * enzyme * dimer,
                  per_cycle=[spend(1, dimer), form(2, monomer)], publish_extent=True)


active = cell.stock(nucleus, "accessible_uspl1", U)
dimer = cell.stock(nucleus, "unanchored_sumo3_dimer", U)
parts: tuple[Component, ...] = (
    DimerExchange(donor=charged, released=free, monomer=mature, dimer=dimer, enzyme=active).named("uspl1_dimerexchange"),
    Access(pool=mature).named("mature_sumo3_access"),
    synthesis(active, 0 * U / T, source="Optional accessible USPL1 supply."),
    degradation(active, 0.1 / T, source="Match free E1 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dimer: 0 * U}
