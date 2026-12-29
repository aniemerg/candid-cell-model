"""Alternative ER O-fucosylation of the l06_pofut4 pulse.

R-HSA-9935449, R-HSA-9935469 and doi:10.1038/s41589-024-01815-x. Human HEK293T
EMI domain experiments support overlapping acceptors and reduced secretion
without O-fucose. Follow one shared eligible site per cargo equivalent.
Assign the secretion difference to ER export competence as an assumption.
No specific SEC24 recognition inferred. Both forms can leave the ER.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional,
    reads_amount, share,
)
from runs.contributions.l06_pofut4 import bare, gdp, lumen, marked
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EmiFut10(Component):
    source = (
        "Borrow FUT11 transfer scale 1/(U² T) absent relative kinetic data. "
        "Assume up to three pools per T available to transfer and export."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    sites = share(site, capacity=limit * site, grant=proportional)
    donors = share(donor, capacity=limit * donor, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * donor * site,
        per_cycle=[move(1, donor, spent), move(1, site, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_pofut3", U)
parts: tuple[Component, ...] = (
    EmiFut10(enzyme=active, donor=lumen, spent=gdp, site=bare, product=marked),
    synthesis(active, 0.05 * U / T, source="Borrow FUT11 supply for 1 U active."),
    degradation(active, 0.05 / T, source="Borrow FUT11 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


class EmiExportReadiness(Component):
    source = (
        "Assume a 1 T mean wait after FUT11 or FUT10 modification, "
        "comparable to COPII capture at 1 U coat. Double that wait for "
        "unmodified cargo. Commitment ends ER acceptor availability."
    )
    unmodified: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    fast: Stock = reads_amount(U)
    basal = parameter(0.5 / T, nonnegative=True)
    facilitated = parameter(1 / T, nonnegative=True)
    escape = flow(source=unmodified, target=slow, rate=basal * unmodified, publish_total=True)
    mature = flow(source=modified, target=fast, rate=facilitated * modified, publish_total=True)


slow = cell.stock(cytosol, "er_exportable_bare_emi", U)
fast = cell.stock(cytosol, "er_exportable_fucosylated_emi", U)
parts += (EmiExportReadiness(unmodified=bare, modified=marked, slow=slow, fast=fast),)
start.update({slow: 0 * U, fast: 0 * U})
for label, cargo in (("bare_emi", slow), ("fucosylated_emi", fast)):
    loaded, transit, arrived = (
        cell.stock(cytosol, stage + label, U)
        for stage in ("copii_", "outbound_", "golgi_")
    )
    parts += (Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=transit,
                      arrived=arrived).named("export_" + label),)
    start.update({loaded: 0 * U, transit: 0 * U, arrived: 0 * U})
