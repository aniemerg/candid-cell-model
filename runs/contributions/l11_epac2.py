"""At fixed Gs and RAP1A inputs compare KRIT1 release and PDE
access to cAMP with varying EPAC2. Both engaged states hold one
cAMP, the empty intermediate also holds one nucleotide-free RAP1A.
Count displaced GDP and spent GTP separately. No granule output
is inferred from the KRIT1 readout.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rapgef1 import EndosomalC3G, idle, active, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpacExchange(EndosomalC3G):
    source = (
        "R-HSA-381727, PMID 18040047 pancreatic beta-cell cAMP "
        "activation of Rap1 via Epac2. Choose membrane RAP1A and "
        "one activating cyclic nucleotide per RAPGEF4, omitting "
        "the auxiliary low-affinity site. Use cAMP as the reversible "
        "partner in the C3G exchange scheme, including retention "
        "until GTP reload. Borrow C3G 1/(U T) association and exchange, "
        "0.5/T dissociation, with no conversion to molar affinity. "
        "Turnover limited to the unbound form."
    )


free, stimulated, empty = (cell.stock(cytosol, name, U) for name in (
    "membrane_accessible_epac2", "camp_epac2", "camp_epac2_nucleotide_free_rap1a",
))
parts: tuple[Component, ...] = (
    EpacExchange(adaptor=camp, enzyme=free, recruited=stimulated, resting=idle,
                 empty=empty, loaded=active, gdp=gdp, gtp=gtp),
    Access(pool=free).named("epac2_free_access"),
    Access(pool=stimulated).named("epac2_engaged_access"),
    synthesis(free, 0 * U / T, source="Optional EPAC2 pulse."),
    degradation(free, 0.1 / T, source="Borrow C3G mean residence 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, stimulated, empty)}
