"""Collagen-first nidogen-2 retention alongside the NID1 route.

Q14112. PMID 9733643 reports comparable recombinant human NID2 and
NID1 binding to collagen IV but moderate NID2 recognition of the
laminin gamma1 epitope. Assume a collagen-bound NID2 can capture
laminin-111, released first on reversal. Resolve the initial network
assembly interval before further receptor attachment.

At fixed NID1 vary extracellular NID2. Compare CPX-1265 assembly
and collagen VII attachment. Each occupied node retains sixteen
COL4A1, eight COL4A2 and one NID2. The bridge adds one laminin-111.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col7_iv import BasementAnchor
from runs.contributions.l02_network_iv import node
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import laminin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NidogenNode(BasementAnchor):
    source = (
        "Use a monomeric NID2 on the ligand port instead of collagen VII "
        "dimer. Match NID1 network contact 1/(U T) and 10 T residence."
    )


class NidogenLaminin(TransContact):
    source = (
        "Assume 1/(U T) association but 2 T residence versus 10 T "
        "on NID1 to represent qualitatively weaker epitope retention."
    )


free = cell.stock(cytosol, "extracellular_nidogen2", U)
bound = cell.stock(cytosol, "matrix_nid2_iv112", U)
bridge = cell.stock(cytosol, "matrix_nid2_iv112_laminin111", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("nid2_node_access"),
    NidogenNode(dimer=free, network=node, bridge=bound),
    NidogenLaminin(receptor=bound, sites=laminin, occupied=bridge),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, bridge: 0 * U}
