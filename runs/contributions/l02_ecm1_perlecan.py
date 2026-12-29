"""PMID 12604605, domain mapping and partial dermal colocalization.
ECM1 C-terminal contact with EGF-like modules flanking LG2 in
perlecan V. In the dermal cohort count only the first matrix
attachment. Assume occupied cores and ECM1a cannot diffuse to
another patch while held. This bounds redistribution without
inferring competition for the same epitope as laminin or DAG1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_ecm1 import free, SkinMatrixContact
from runs.contributions.l02_hspg2 import perlecan
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DermalRetention(SkinMatrixContact):
    source = (
        "Borrow 1/(U T) encounter and 10 T residence from ECM1a "
        "laminin contact. Assume one ECM1a per intact domain V."
    )


held = cell.stock(cytosol, "dermal_perlecan_v_ecm1a", U)
parts: tuple[Component, ...] = (
    DermalRetention(dimer=free, network=perlecan, bridge=held),
)
# Compare laminin-332 decoration with matched ECM1a pulses. Count held
# in both extracellular totals, protected from free ECM1a turnover.
start: dict[Stock, Quantity] = {held: 0 * U}
