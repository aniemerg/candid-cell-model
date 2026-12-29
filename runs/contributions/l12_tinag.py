"""PMID 8770961. Human HK-2 proximal tubule adhesion implicates
alpha3beta1 and alphaVbeta3. Use existing talin-associated beta1
as alpha3 only in this renal pulse, excluding incompatible beta1
ligands. Track matrix contacts without assigning protease activity.

At matched vitronectin input vary ER-ready TINAG and compare beta3
occupancy with beta1 available for uptake. Add every state once
toward TINAG. Only loaded holds coat. Each adhesion holds one
receptor and one talin unit and excludes the other contact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_sned1 import MatrixAccess, SnedContact, attached, engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TinagContact(SnedContact):
    source = (
        "Assume a single effective adhesive patch. Borrow 1/(U T) "
        "capture and 2 T residence from SNED1 for both receptors. "
        "Ignore differences in matrix immobilization."
    )


er, loaded, transit, golgi, site, beta1, beta3 = stocks = tuple(
    cell.stock(cytosol, "tinag_" + state, U) for state in
    ("er", "copii", "outbound", "golgi", "matrix", "alpha3_beta1_talin", "alphav_beta3_talin")
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("tinag_exit"),
    SurfaceDelivery(arrived=golgi, exposed=site).named("tinag_deposit"),
    MatrixAccess(site=site).named("tinag_access"),
    TinagContact(matrix=site, receptor=attached, associated=beta1).named("tinag_beta1"),
    TinagContact(matrix=site, receptor=engaged, associated=beta3).named("tinag_beta3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
