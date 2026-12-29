"""P51512 long membrane form. Can FN1 delay collagen III turnover?

PMID 10411655 reports approximately fivefold higher efficiency
on type III for truncated human MT3 versus MT1 and similar FN
fragment patterns. Apply only the collagen ratio, comparing one
productive unit of each enzyme regardless of oligomer count.
Select accessible pericellular substrate. Do not infer identical
FN cleavage sites. Keep its fragment sets separate from MMP14.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp13 import CollagenaseThree, iii
from runs.contributions.l02_adamts2 import third
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceMTThree(CollagenaseThree):
    source = (
        "Scale the MMP14 type III productive encounter of 1/6.5 per "
        "U per T. Borrow unit FN encounter and common 5 T dwell. "
        "Release the catalytic unit, buffering water and active zinc."
    )


active, bound, occupied, fragments = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_active_mmp16", "surface_mmp16_collagen_iii", "surface_mmp16_fn1", "mmp16_fn1_fragment_sets",
))
parts: tuple[Component, ...] = (
    Access(pool=active).named("mmp16_access"),
    SurfaceMTThree(free=active, substrate=third, held=bound, product=iii,
                   capture=(5 / 6.5) / (U * T)).named("mmp16_iii"),
    SurfaceMTThree(free=active, substrate=free, held=occupied, product=fragments).named("mmp16_fn1"),
    synthesis(active, 0 * U / T, source="Optional processed surface input."),
    degradation(active, 0.05 / T, source="Borrow free MMP14 20 T residence."),
)
# Compare gelatin availability and TGM2 retention across FN inputs.
# Each complex holds one catalytic unit. Count each cut as a trimer
# or FN equivalent, retaining all fragments in a single set.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
