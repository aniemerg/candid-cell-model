"""Q9ULP9 TBC1D24. Hold ARF6-GDP back from its exchange factors.

PMID 20727515 (Falace et al. 2010, Am J Hum Genet; coimmunoprecipitation
and neurite assays): TBC1D24 binds ARF6, and its overexpression
increases neurite length and arborization. PMID 32004315 (Lin et al.
2020, PLoS Genet; knockdown and knock-in mouse hippocampus): TBC1D24
maintains dendritic spines through inhibition of ARF6.

Neither abstract states which nucleotide form is bound or a catalytic
mechanism, and no GAP activity toward ARF6 is assigned here. Assumed
reading: TBC1D24 takes one mobile ARF6-GDP (l02_arap2) into a held
state and returns it unchanged on release. That inhibits ARF6 by
supply. The held ARF6 is out of reach of the exchange routes that
reload it (CYTH1, CYTH3, EFA6A, IQSEC1 and IQSEC2), so less surface
ARF6-GTP reaches AP2, the exocyst and the other readers. Replace the
form or add a hydrolysis term if direct evidence supports one. The
predicted Rab GAP role in UniProt is not modeled.

Neuronal context, off without a TBC1D24 input. Compare surface ARF6-GTP
and ARF6-dependent recycling at matched ARF6 and exchange factor while
TBC1D24 varies. The held form counts once toward ARF6 and its bound GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_arap2 import mobile
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArfSixHold(TransContact):
    source = (
        "PMID 20727515 binding, PMID 32004315 inhibition. No affinity "
        "measured. Assumed: 1:1 with ARF6-GDP, with the 1/(U T) capture "
        "and 2 T residence of the borrowed contact class, the same "
        "scales the ARF6 exchange factors use for their encounters."
    )


free = cell.stock(cytosol, "available_tbc1d24", U)
held = cell.stock(cytosol, "tbc1d24_arf6_gdp", U)
parts: tuple[Component, ...] = (
    ArfSixHold(receptor=free, sites=mobile, occupied=held).named("l06_tbc1d24_arf6_gdp_hold"),
    Access(pool=free).named("l06_tbc1d24_free_access"),
    synthesis(free, 0 * U / T, source="Optional neuronal TBC1D24 supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
