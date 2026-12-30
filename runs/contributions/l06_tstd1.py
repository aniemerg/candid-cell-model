"""Cytosolic initial-rate branch only. Follow SAT1 exchange and GSH
left for glyoxalase. Two sulfur atoms in thiosulfate yield one in
sulfite and one carried first by enzyme then by GSH. Keep both products
separate from matrix ETHE1. Reverse flux unresolved at high products.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l06_cth import gsh
from runs.contributions.l08_sat1 import thio
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ThioTransfer(Component):
    source = (
        "Q8NFU3 RHEA:55976 PMID 24981631 human TSTD1, alkaline assay "
        "without coupled dioxygenase. Borrow apparent Km at 1 mM/U: "
        "14 U thiosulfate and 1 U glutathione. No claim of cytosolic "
        "pH equivalence. Equal half-reaction maxima 2/T assumed. With "
        "2 Km in each leg the steady ping-pong rate per enzyme is "
        "(1/T)/(1 + 14 U/thiosulfate + 1 U/GSH). Protons buffered."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    sulfite: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    donor_km = parameter(14 * U, within=(0.001, 1000))
    thiol_km = parameter(1 * U, within=(0.001, 1000))
    charge = cycle(rate=turnover * free * donor / (2 * donor_km + donor),
                   per_cycle=[move(1, free, loaded), move(1, donor, sulfite)], publish_extent=True)
    transfer = cycle(rate=turnover * loaded * thiol / (2 * thiol_km + thiol),
                     per_cycle=[move(1, loaded, free), move(1, thiol, product)], publish_extent=True)


free, loaded, sulfite, gssh = (
    cell.stock(cytosol, name, U) for name in ("active_tstd1", "tstd1_persulfide", "sulfite", "glutathione_persulfide")
)
parts: tuple[Component, ...] = (
    ThioTransfer(free=free, loaded=loaded, donor=thio, thiol=gsh, sulfite=sulfite, product=gssh),
    Access(pool=free).named("tstd1_access"),
    Access(pool=thio).named("cytosolic_thiosulfate_access"),
    synthesis(free, 0.05 * U / T, source="Assume balanced input for one idle U."),
    degradation(free, 0.05 / T, source="Borrow SAT1 20 T lifetime for unoccupied enzyme."),
)
start: dict[Stock, Quantity] = {free: 1 * U, loaded: 0 * U, sulfite: 0 * U, gssh: 0 * U}


# TSTD1 (UniProt Q8NFU3, RHEA:55976) supplies the cytosol pool read by ThioTransfer.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TSTD1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
