"""Q9H0V9. Can deglucosylation expose competing ER lectin clients?

PMID 12609988 describes resident VIPL. PMID 17621594 supports
binding an unglucosylated high-mannose branch. Select exposed
Man9 sites on the existing loop reporter and folded procathepsin Z
as conditional glycan matches, without asserting protein preference
or direct LMAN1 handoff. A bound chain must dissociate before capture
by coat or shuttle. No additional glucose release, glycan transfer
or lectin export. Hepatocyte total copies do not set free sites.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_lman1 import cargo
from runs.contributions.l02_loop_ganab import g0
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ViplRetention(ProteoglycanRetention):
    source = (
        "Assume one lumen-facing site per competent VIPL, permissive "
        "calcium and matched LMAN1 1 T unit association and dissociation. "
        "Do not convert recombinant multimer avidity into a rate."
    )


free, loop, pro = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_free_lman2l", "er_lman2l_loop_m9", "er_lman2l_proctsz_m9",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("vipl_site_access"),
    Access(pool=g0).named("loop_m9_access"),
    Access(pool=cargo).named("proctsz_m9_access"),
    ViplRetention(core=free, partner=g0, bound=loop, off=1 / T).named("vipl_loop"),
    ViplRetention(core=free, partner=cargo, bound=pro, off=1 / T).named("vipl_proctsz"),
    synthesis(free, 0 * U / T, source="Conditional ER lectin input."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime as for OST-A."),
)
# Vary glucosidase II access and compare ERGIC procathepsin arrival
# at equal COPII capacity. Each occupied lectin retains one client
# and one nine-mannose glycan, counted before Golgi trimming.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
