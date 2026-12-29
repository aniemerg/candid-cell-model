"""R-HSA-8948143. Event title conflicts with its SRC catalyst.
PMC5173264 assigns Tyr18 to SRC and Ser13 to CK2 and supports
reduced LC3 affinity with Tyr18 phosphorylation. PMID 24746696
supports the Ser13 cycle. Follow the curated order, with no
requirement for Ser13 priming inferred outside this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer
from runs.contributions.l09_fundc1_s13 import ps13
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Fundc1Tyr18(CadherinTailTransfer):
    source = (
        "Assume a cytosolic SRC fraction accessible at the outer membrane "
        "separate from adhesion-associated FAK:SRC. Borrow the preceding "
        "transfer scale, 1/T at unit kinase and saturating ATP, 1 U "
        "ATP midpoint. One ADP and a second phosphate retained per patch."
    )


src = cell.stock(cytosol, "mito_accessible_active_src", U)
dual = cell.stock(cytosol, "mito_fundc1_ps13_py18", U)
parts: tuple[Component, ...] = (
    Fundc1Tyr18(kinase=src, before=ps13, after=dual, atp=atp_c, adp=adp_c),
    synthesis(src, 0 * U / T, source="Optional local kinase pulse."),
    degradation(src, 0.05 / T, source="Borrow cytosolic CK2 20 T mean lifetime."),
)
# Compare remaining singly marked patches at fixed Ser13 input.
start: dict[Stock, Quantity] = {src: 0 * U, dual: 0 * U}
