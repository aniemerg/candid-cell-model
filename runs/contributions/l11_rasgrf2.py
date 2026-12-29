"""Vary the supplied active RASGRF2 fraction at equal GDP-RAC1.
Compare RhoGDI extraction at plexin and ARMUS capture. Occupancy
of the GEF keeps RAC1 away from both until nucleotide rebinding.
Count empty in both totals, with GDP released and no GTP yet spent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_grab import GrabExchange
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RacActivation(GrabExchange):
    source = (
        "O14827 PMID 9707409 supports Ras-GRF2-mediated Rac activation "
        "as well as physical association. Select a membrane-accessible "
        "Rac1 cohort. Treat recruitment and calcium context as upstream "
        "of supplied active GEF, without equating calmodulin binding "
        "with catalysis. No Ras competition assumed across distinct "
        "exchange domains. Use GRAB sequential nucleotide exchange "
        "as a hypothesis with equal GDP and GTP encounters, Kalirin "
        "unit rate scale and 2/T allocation. Kalirin owns basal reset."
    )


active = cell.stock(cytosol, "membrane_active_rasgrf2", U)
empty = cell.stock(cytosol, "rasgrf2_nucleotide_free_rac1", U)
parts: tuple[Component, ...] = (
    RacActivation(gef=active, off=inactive, empty=empty, on=rac, displaced=gdp, donor=gtp),
    synthesis(active, 0 * U / T, source="Optional preactivated RASGRF2 pulse."),
    degradation(active, 0.1 / T, source="Borrow Kalirin 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, empty: 0 * U}
