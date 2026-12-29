"""At matched low RhoA-GTP and PIP2 input, compare ezrin tethering
and free cortical filament with and without local SLK. Each transfer
retains docked lipid and ezrin and consumes one ATP. The shared
T567 reset returns phosphate after tether release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ezrin import docked, marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalEzrinKinase(Component):
    source = (
        "Q9H2G2. PMID 23209304 implicates both LOK and SLK in apical "
        "ezrin phosphocycling in polarized epithelial cells. Isolate "
        "SLK already competent at the apical surface. Borrow l01_ezrin "
        "ROCK2 dilute rate at maximal upstream activation. No additional "
        "Rho dependence assigned to this active fraction."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "apical_active_slk", U)
route = ApicalEzrinKinase(kinase=active, substrate=docked, product=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional prelocalized epithelial cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime beyond tether exchange."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
