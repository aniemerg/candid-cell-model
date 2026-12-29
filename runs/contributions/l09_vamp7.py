"""R-HSA-376357. Follow a pulse of calcium-licensed lysosomal VAMP7
sites through surface fusion and the existing AGFG1/NSF pathway.
Count one VAMP7 and one SNAP23-STX4 pair per cis set throughout
that route. Restrict its optional initial cis pulse to the same pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_agfg1 import surface, partners
from runs.contributions.l11_snap23 import pair, snap, syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysosomalFusion(Component):
    source = (
        "PMID 14993220, calcium-dependent lysosome exocytosis and "
        "SNARE association in mammalian cells. Absorb synaptotagmin "
        "activation into licensed input. Select HEXB-bearing events, "
        "one soluble dimer tracer per set by convention. Dilute cargo "
        "sampling at 1 U HEXB recovers l11_snap23 engagement scale. "
        "Assume 1 T redistribution after NSF releases individual partners."
    )
    licensed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    engagement = parameter(2 / (U * U * T), nonnegative=True)
    return_rate = parameter(1 / T, nonnegative=True)
    fuse = cycle(rate=engagement * licensed * pair * lumen,
                 per_cycle=[move(1, licensed, cis), spend(1, pair), move(1, lumen, outside)],
                 publish_extent=True)
    recycle = cycle(rate=return_rate * released,
                    per_cycle=[spend(1, released), form(1, snap), form(1, stx)])


licensed = cell.stock(lysosome, "licensed_vamp7", U)
# Cell-associated exterior counter as in l06_wnt1. No cytosolic HEXB activity.
outside = cell.stock(cytosol, "external_hexb_dimers", U)
parts: tuple[Component, ...] = (
    LysosomalFusion(licensed=licensed, pair=pair, lumen=dimer, outside=outside,
                    cis=surface, released=partners, snap=snap, stx=syntaxin),
    Access(pool=dimer).named("hexb_release_or_retirement"),
)
start: dict[Stock, Quantity] = {licensed: 0 * U, outside: 0 * U}
