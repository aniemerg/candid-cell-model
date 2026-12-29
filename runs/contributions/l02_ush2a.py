"""O75445 PMID 14676276. Use the short extracellular usherin
cohort, separate from transmembrane ankle-link complexes. The LE
region binds collagen IV at 7S. Select assembled alpha112 junctions
as accessible patches, without assigning chain specificity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_network_iv import node
from runs.contributions.l03_collagen_iv import collagen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UsherinContact(MatrixContact):
    source = (
        "Assume one usherin per accessible patch. Borrow alpha1 "
        "integrin 1/(U T) capture and 2 T residence. Treat each patch "
        "as singly occupied, an upper bound on steric competition "
        "without inferring that receptor epitopes coincide."
    )


free = cell.stock(cytosol, "matrix_short_usherin", U)
held = collagen("node_112_short_usherin")
parts: tuple[Component, ...] = (
    UsherinContact(receptor=free, matrix=node, bound=held),
)
# Vary free usherin during network assembly. Compare talin-associated
# contacts. Include eight protomers and one usherin per occupied node.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
