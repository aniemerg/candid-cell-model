"""O60759 CYTIP and Q15438 cytohesin-1. Vary cytokine-induced CYTIP at
fixed cytohesin-1 and compare PIP3-recruited cytohesin-1, ARF5 and
ARF6 exchange, and the free cytohesin-1 left for SCF-FBXW11.

PMID 12606567 (Boehm 2003, EMBO J 22:1014, Jurkat cells and
hematopoietic cells): CYTIP is induced by cytokines, binds
cytohesin-1, and takes it off the membrane into the cytoplasm.
Membrane detachment of cytohesin-1 needed CYTIP, and stimulated
adhesion fell with it. Here a cytoplasmic CYTIP holds one free
cytohesin-1. A held molecule cannot be recruited by PIP3 or tagged by
SCF-FBXW11. Detachment is not a separate step: membrane cytohesin-1
leaves at its existing 2 T residence in l01_cyth1 and is then caught.

Kept apart: PMID 11867758 (Tang 2002, purified proteins) reports that
the same protein raises cytohesin-1 exchange on ARF1 in vitro. No
stimulation is modeled, because the held pair is not at the membrane
where exchange is counted here. That is an unknown and not a zero.
PMID 17577583 gives a SNX27 contact for CYTIP with no change shown
and is left out. Lymphocyte context. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cyth1 import free as cytohesin
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytoplasmicHold(SkaPairing):
    source = (
        "PMID 12606567 gives direction only. Assumed 1:1 hold "
        "through the two coiled coils, 1/(U T) encounter and 2 T "
        "residence, equal to the PIP3 recruitment scale of "
        "l01_cyth1 so that at 1 U CYTIP and 1 U lipid the two "
        "draws on free cytohesin-1 start even."
    )


# Owned here: free CYTIP and the held pair. Free cytohesin-1 keeps its
# owner and its one policy (the access share of ArfExchange in
# l01_cyth1). The pair has one route out and carries no policy.
cytip = cell.stock(cytosol, "cytoplasmic_free_cytip", U)
held = cell.stock(cytosol, "cytip_held_cyth1", U)
parts: tuple[Component, ...] = (
    CytoplasmicHold(first=cytip, second=cytohesin, pair=held).named("l01_cytip_holds_cyth1"),
    Access(pool=cytip).named("l01_free_cytip_access"),
    synthesis(cytip, 0 * U / T, source=(
        "Optional cytokine-induced supply, off by default. No Translation "
        "makes CYTIP yet. The induced amount is unknown and not zero."
    )),
    degradation(cytip, 0.05 / T, source=(
        "Borrow the 20 T free cytohesin-1 lifetime. The only loss of CYTIP. "
        "The held pair is protected."
    )),
)
start: dict[Stock, Quantity] = {cytip: 0 * U, held: 0 * U}
