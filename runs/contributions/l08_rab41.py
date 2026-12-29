"""A membrane-accessible Rab41 cycle supports ER-to-Golgi traffic.

Q5JT25 rows 467492 and 467499. PMID 23936529 reports Golgi disorganization
and partial impairment of ER-to-Golgi transit in HeLa cells. Rab41 puncta
were largely peripheral. Use a cytosolic-face pool and an indirect effect
on arrival, without restricting all active protein to the Golgi or assigning
a direct interaction with BET1. The existing BET1 grant still limits entry.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, move,
    parameter, proportional, reads_amount, reads_flow, share,
)
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import export
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab41Cycle(Component):
    source = (
        "Q5JT25 GO:0003924. Use effective nucleotide exchange at fixed "
        "unresolved GEF availability. At 1 U donor, assume reload twice "
        "as fast as reset. Each reload displaces bound GDP. Hydrolysis "
        "retains the Rab and releases phosphate. Water and H+ implicit. "
        "Preserve half basal transit without active Rab and restore the "
        "full original request at 0.25 U active."
    )
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    arrival: Flow = reads_flow(U / T)
    exchange = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    gain = parameter(2 / U, nonnegative=True)
    access = share(inactive, capacity=ceiling * inactive, grant=proportional)
    load = cycle(
        rate=exchange * inactive * donor,
        per_cycle=[move(1, inactive, active), move(1, donor, spent)],
        publish_extent=True,
    )
    reset = cycle(
        rate=hydrolysis * active,
        per_cycle=[move(1, active, inactive), form(1, phosphate)],
        publish_extent=True,
    )
    organize = control(target=arrival, replace=arrival.baseline * (0.5 + gain * active))


inactive = cell.stock(cytosol, "rab41_gdp", U)
active = cell.stock(cytosol, "rab41_gtp", U)
switch = Rab41Cycle(inactive=inactive, active=active, donor=gtp, spent=gdp,
                    phosphate=phosphate_c, arrival=export.deliver)
supply = synthesis(inactive, 0.025 * U / T, source="Net arrival with bound GDP from outside the pulse.")
loss = degradation(inactive, 0.1 / T, source="Assume retirement only in GDP state over 10 T, GDP exits too.")
parts: tuple[Component, ...] = (switch, supply, loss)
# Illustrative 0.5 U split equally. Count both nucleotide states for Rab mass.
start: dict[Stock, Quantity] = {inactive: 0.25 * U, active: 0.25 * U}
