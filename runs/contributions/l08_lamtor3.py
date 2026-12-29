"""Q9UHA4. Human pentamer PDB 6EHP supports LAMTOR2:3 and
LAMTOR4:5 on LAMTOR1. Select the ARL5-accessible cohort under
sustained amino acid input (doi:10.1038/s41467-018-07444-y).
Assume vacant anchored 1:4:5 sets capture preformed 2:3 dimers.
Only assembled Ragulator supports the existing exchange reaction.

At matched additional sets, LAMTOR2 and ARL5B-GDP, vary LAMTOR3
and compare TGN GARP and retrograde cargo. Track each 2 and 3
in free, paired, pentamer and loss, allowing for the independent
basal delivery of intact Ragulator already in l11_arl5b.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arl5b import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RagulatorAssembly(Component):
    source = (
        "Assume stable assembly in two encounters, each on the "
        "1 T scale of assisted GARP recruitment at unit partner."
    )
    p14: Stock = reads_amount(U)
    mp1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair_up = cycle(rate=association * p14 * mp1, per_cycle=[move(1, p14, pair), spend(1, mp1)])
    attach = cycle(rate=association * pair * anchor, per_cycle=[move(1, anchor, complete), spend(1, pair)],
                   publish_extent=True)


p14, mp1, pair, anchor = (cell.stock(cytosol, name, U) for name in (
    "free_lamtor2", "free_lamtor3", "lamtor2_lamtor3", "anchored_lamtor1_4_5",
))
parts: tuple[Component, ...] = (
    RagulatorAssembly(p14=p14, mp1=mp1, pair=pair, anchor=anchor, complete=gef),
    Access(pool=p14).named("lamtor2_access"),
    Access(pool=mp1).named("lamtor3_access"),
    *(synthesis(p, 0 * U / T, source="Supplementary finite assembly pulse.") for p in (p14, mp1)),
    *(degradation(p, 0.1 / T, source="Borrow intact Ragulator lifetime.") for p in (p14, mp1)),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (p14, mp1, pair, anchor)}
