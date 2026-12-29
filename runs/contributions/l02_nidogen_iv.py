"""R-HSA-2426450. Use the nidogen-1 already bound to gamma1
laminins 211 and 221 (PMID 7781764), extrapolating the recombinant
IV interaction (PMID 1717261) to both. Select one contact per free
alpha112 node. Hold the whole assembly outside receptor recruitment
until dissociation in this short retention window.

Compare 211 available to DAG1 with and without 221 at matched nodes.
Each bridge contains one node, one nidogen, one alpha2 and gamma1,
and beta1 or beta2 according to the input. Node allocation is shared
with laminin-111, collagen VII and integrin contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col7_iv import BasementAnchor
from runs.contributions.l02_network_iv import node
from runs.contributions.l05_laminin211 import retained
from runs.contributions.l12_nidogen221 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamininNodeContact(BasementAnchor):
    source = (
        "R-HSA-2426450. The dimer port counts a laminin:nidogen complex. "
        "Match 111 network contact 1/(U T) and 10 T residence."
    )


class Retained221Access(Component):
    source = "Assume 2/T access to retained 221 for release or network contact."
    retained: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(retained, capacity=limit * retained, grant=proportional)


first = cell.stock(cytosol, "matrix_laminin211_nidogen_iv112", U)
second = cell.stock(cytosol, "matrix_laminin221_nidogen_iv112", U)
parts: tuple[Component, ...] = (
    Retained221Access(retained=sites),
    LamininNodeContact(dimer=retained, network=node, bridge=first).named("laminin211_network"),
    LamininNodeContact(dimer=sites, network=node, bridge=second).named("laminin221_network"),
)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
