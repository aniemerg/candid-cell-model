"""A PS tracer at the ER–phagophore interface.

Q2TAZ0 RHEA:38663. PMID 30952800 reports multi-lipid binding and
transfer by ATG2A. PMID 31271352 supports WIPI1/4-assisted tethering
at PI3P-containing vesicles in vitro. Compare ORP6 and PDZD8 access
at matched VPS34 drive. Include phagophore PS in the shared tracer
balance. Keep it distinct from PE used in LC3 lipidation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_orp6 import er_ps
from runs.contributions.l09_pi3p import pi3p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PhagophoreTransfer(Component):
    source = (
        "Use freely exposed PI3P as a rapid recruitment signal with "
        "weak basal tethering and negligible occupancy. Explicit WIPI1 "
        "tethers use the separate bound carrier pool. Borrow PDZD8 "
        "0.5 U half recruitment and symmetric 0.25/(U T) transfer for "
        "equal effective patch capacities. Assume negligible transit "
        "inventory and no ATP coupling for this lipid."
    )
    carrier: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    turnover = parameter(0.25 / (U * T), nonnegative=True)
    _rate = turnover * carrier * signal / (0.5 * U + signal)
    donate = flow(source=er, target=patch, rate=_rate * er, publish_total=True)
    recover = flow(source=patch, target=er, rate=_rate * patch, publish_total=True)


active = cell.stock(cytosol, "contact_competent_atg2a", U)
patch = cell.stock(cytosol, "phagophore_ps", U)
transfer = PhagophoreTransfer(carrier=active, signal=pi3p, er=er_ps, patch=patch)
parts: tuple[Component, ...] = (
    transfer,
    synthesis(active, 0.1 * U / T, source="Match PDZD8 1 U idle cohort supply."),
    degradation(active, 0.1 / T, source="Borrow PDZD8 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, patch: 0 * U}
