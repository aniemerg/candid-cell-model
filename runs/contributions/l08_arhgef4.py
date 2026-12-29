"""Q9NR80. doi:10.1038/nsmb1290 supports relief of Asef
autoinhibition by APC. Select CDC42 per PMID 17214551 instead
of assuming all listed Rho substrates respond equally. Distinguish
ARHGEF4 from SPATA13, the Asef2 subject of PMID 17599059.

Use the same accessible cortical APC fraction as l08_spata13.
Compare Asef2 capture, Axin availability and CDC42 delivery to
WASL at matched APC with changing ARHGEF4. Each occupied site
holds one APC and one Asef. One GTP replaces one GDP with no
hydrolysis during exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l08_spata13 as partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalAsef(partner.AsefExchange):
    source = (
        "Borrow Asef2 1/(U² T) exchange coefficient to compare allocation "
        "under equal activities. No quantitative paralog preference implied."
    )


free = cell.stock(cytosol, "free_arhgef4", U)
held = cell.stock(cytosol, "cortical_apc_arhgef4", U)
parts: tuple[Component, ...] = (
    partner.AsefContact(receptor=partner.apc, sites=free, occupied=held).named("asef_apc_binding"),
    CorticalAsef(recruited=held, off=partner.resting, on=partner.active,
                 donor=partner.gtp, displaced=partner.gdp),
    Access(pool=free).named("arhgef4_access"),
    synthesis(free, 0 * U / T, source="Optional Asef supply."),
    degradation(free, 0.1 / T, source="Match Asef2 free lifetime and bound protection."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
