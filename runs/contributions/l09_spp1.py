"""R-HSA-4086205. PMID 11375993 identifies two shared cuts
in human osteopontin and a third, intervening MMP3-specific site.
Follow one optional ordered path from a free extracellular input.
Compare intact nidogen and decorin at fixed protease amounts. Make
no assumption that fragments lose receptor binding.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mmp7 import active as seven
from runs.contributions.l09_mmp3 import active as three
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OsteopontinCut(AggrecanCollagenase):
    source = (
        "Assume cuts after 166 and 210 in that order, then optional "
        "processing after 201. Borrow opticin capture 1/(U T) and "
        "release 0.2/T even for fragments. One enzyme per encounter."
    )


intact, tail, amino, middle, end, left, right = states = tuple(
    cell.stock(cytosol, "matrix_spp1_" + name, U)
    for name in ("intact", "after166", "amino", "middle", "end", "middle_left", "middle_right")
)
parts: tuple[Component, ...] = (
    Access(pool=intact).named("spp1_access"), Access(pool=tail).named("spp1_tail_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
for number, substrate, residual, released, enzymes in (
    (166, intact, tail, amino, ((3, three), (7, seven))),
    (210, tail, middle, end, ((3, three), (7, seven))),
    (201, middle, left, right, ((3, three),)),
):
    for isoform, enzyme in enzymes:
        name = f"spp1_mmp{isoform}_{number}"
        bound = cell.stock(cytosol, "matrix_held_" + name, U)
        start[bound] = 0 * U
        parts += (OsteopontinCut(enzyme=enzyme, substrate=substrate, bound=bound,
                                 residual=residual, released=released).named(name),)
# Count intact, first complexes and amino for initial input. End equals
# free middle plus the 201 complex plus either final middle fragment.
