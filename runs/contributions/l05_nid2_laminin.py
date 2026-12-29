"""R-HSA-2327803. PMID 9733643 supports human NID2 recognition
of gamma1 and collagen IV. Resolve the laminin-first alternative
on intact 111, 211, 221, 511 and 521. For 111, assume independent
collagen and laminin contacts. Close the binding cycle through
the existing collagen-first product, matching both rate pairs.
For other laminins stop at the first contact without assigning
the resulting complex to a particular collagen IV network.

Compare NID1 availability for other laminins and type XIII binding
at fixed NID2. Each complex holds one NID2 and one trimer. Include
one type IV node in the 111 bridge irrespective of assembly order.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nid2 import NidogenNode, NidogenLaminin, free, laminin, node, bridge
from runs.contributions.l05_perlecan_ln import ln211, ln221, ln511, ln521
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FreeNidogenCapture(NidogenLaminin):
    source = "Assume the collagen-first 1/(U T) capture and 2 T residence for all exposed gamma1 contacts."


class SecondContact(NidogenNode):
    source = "Borrow NID2 1/(U T) node capture and 10 T residence with intact laminin still attached."


labels = ("111", "211", "221", "511", "521")
states = tuple(cell.stock(cytosol, "matrix_nid2_ln" + name, U) for name in labels)
parts: tuple[Component, ...] = (
    *(FreeNidogenCapture(receptor=free, sites=pool, occupied=held).named("nid2_ln" + name)
      for name, pool, held in zip(labels, (laminin, ln211, ln221, ln511, ln521), states)),
    Access(pool=states[0]).named("nid2_ln111_access"),
    Access(pool=bridge).named("nid2_ln111_iv112_access"),
    SecondContact(dimer=states[0], network=node, bridge=bridge),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
