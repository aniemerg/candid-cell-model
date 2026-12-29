"""A finite Golgi TMEM115 pulse modulates effective retrieval transit.

Q12893 rows 388093, 388112. PMID 24806965 reports COG interaction and
delays in induced Golgi-to-ER transport after either depletion or excess
in cultured cells. Borrow the nonmonotone direction as a hypothesis for
two basal COPI routes. Excess free TMEM115 might recruit incomplete sets.
Do not infer ER membrane localization or a direct fusion role.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    proportional, reads_amount, reads_flow, share, spend,
)
from runs.contributions import l02_man1b1, l11_cog, l11_copi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CogRecruitment(Component):
    source = (
        "Assume one reusable TMEM115 site per COG equivalent. Borrow "
        "intra-Golgi capture scale and a 1 T residence. Share COG access "
        "at up to two turnover requests per site per T."
    )
    cog: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cog, capacity=ceiling * cog, grant=proportional)
    recruit = cycle(
        rate=association * cog * scaffold,
        per_cycle=[spend(1, cog), spend(1, scaffold), form(1, occupied)],
    )
    release = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, cog), form(1, scaffold)],
    )


class RetrievalSupport(Component):
    source = (
        "Assume productive Golgi organization shortens the pooled time "
        "from uncoating to ER arrival. At 0.25 U recruited, double basal "
        "transit absent inhibition. Free TMEM115 at 1 U halves this gain."
    )
    transit: Flow = reads_flow(U / T)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    gain = parameter(4 / U, nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    support = control(
        target=transit,
        replace=transit.baseline * (1 + gain * occupied / (1 + inhibition * scaffold)),
    )


free = cell.stock(cytosol, "golgi_tmem115", U)
bound = cell.stock(cytosol, "golgi_tmem115_cog", U)
binding = CogRecruitment(cog=l11_cog.cog, scaffold=free, occupied=bound)
surface = RetrievalSupport(transit=l11_copi.retrieval.restore, scaffold=free,
                           occupied=bound).named("surface_retrieval_support")
glycan = RetrievalSupport(transit=l02_man1b1.retrieval.restore, scaffold=free,
                          occupied=bound).named("glycan_retrieval_support")
parts: tuple[Component, ...] = (binding, surface, glycan)
# Closed optional cohort. Add free alongside either recognition-enabled
# pulse. Include bound in both the COG and TMEM115 inventories.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
