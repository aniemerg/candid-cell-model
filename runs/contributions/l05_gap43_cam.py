"""P17677 UniProtKB calmodulin binding by similarity. Select neuronal
low-calcium conditions with accessible unphosphorylated GAP43. Use
the same free repaired CaM as l12_iqgap1_cap. No lysophosphatidate
dependence inferred from phylogenetic annotation. Compare IQGAP1
capping at fixed MSRA repair as FBLL1-dependent translation varies.
Count one CaM and one GAP43 per complex. Free GAP43 alone retires.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_gap43 import protein
from runs.contributions.l02_msra import repaired
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuroCalmodulin(BAF45Binding):
    source = (
        "Assume one available IQ contact per translated protein, "
        "1/(U T) encounter and 2 T dwell as for IQGAP1. "
        "Localization and basal calcium folded into effective rates."
    )


held = cell.stock(cytosol, "gap43_calmodulin", U)
parts: tuple[Component, ...] = (
    NeuroCalmodulin(scaffold=protein, partner=repaired, assembled=held),
    Access(pool=protein).named("gap43_protein_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
