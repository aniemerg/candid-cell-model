"""O94885. PMID 23333244, G alpha s and IQGAP1 interactions
in melanocytic cells. Conditional melanocyte pulse using the existing
MC1R signal. Select released GTP-loaded alpha as accessible, without
claiming measured nucleotide selectivity. Assume joint occupancy
temporarily excludes cyclase and RAC1 contacts. Count one GTP and
one Gs alpha in either complex, one IQGAP1 in the final scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_iqgap1 import free
from runs.contributions.l08_asip import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SashContact(InhibitorBinding):
    source = (
        "Assume Gs first, one partner per step and reversible capture "
        "at 1/(U T), 1/T escape as for IQGAP1-RAC1. Limit intrinsic "
        "Gs reset to the free state during the short residence."
    )


scaffold, pair, joint = (
    cell.stock(cytosol, name, U) for name in ("available_sash1", "sash1_gs_gtp", "sash1_gs_gtp_iqgap1")
)
parts: tuple[Component, ...] = (
    SashContact(inhibitor=scaffold, partner=active, bound=pair, release=1 / T).named("sash1_gs"),
    SashContact(inhibitor=pair, partner=free, bound=joint, release=1 / T).named("sash1_iqgap1"),
    Access(pool=active).named("sash1_gs_access"),
    Access(pool=pair).named("sash1_pair_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, pair, joint)}
