"""Endothelial DEL-1 secretion competes for coat and integrin supply.

O43854, PMID 9420328 and Reactome R-HSA-9926519 support EDIL3
adhesion through alphaVbeta3. Supply export-ready ER glycoprotein.
Assume local deposition of one adhesive opportunity per secreted
molecule and permissive folding before entry. As with tenascin,
track only the talin-engaged receptor fraction.

At matched beta3 and vitronectin vary ER EDIL3 input and compare
COPII availability and vitronectin adhesion. Each transit state
retains one EDIL3. The matrix contact retains one EDIL3, one
integrin pair and its talin. No new receptor or coat production.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndothelialContact(TransContact):
    source = (
        "Use tenascin encounter 1/(U T) and 2 T residence, so delivery "
        "and competing site supply determine receptor partition."
    )


er, loaded, outbound, golgi, matrix, adhesion = states = tuple(
    cell.stock(cytosol, "edil3_" + label, U) for label in (
        "er_ready", "copii", "outbound", "golgi", "matrix", "avb3_talin",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("edil3_export"),
    SurfaceDelivery(arrived=golgi, exposed=matrix).named("edil3_deposition"),
    EndothelialContact(receptor=engaged, sites=matrix, occupied=adhesion),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
