"""Q9BVV7 PMID 23260140. J Cell Biol 218:598 (2019) supports
ROMO1-dependent TIM21 association with the human translocase.
Reserve one inserted TIMM21 and ROMO1 per accessory set without
inferring a stable binary complex before contact with TIM23.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_core import Allocation, lateral, sorting, tom
from runs.contributions.l03_tom_transit import TomTransit
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class Tim21Insertion(TomTransit):
    source = (
        "Assume lateral delivery of the single-pass subunit by "
        "standing SORT with rapid processing as for TIMM50. Use "
        "the same unit encounter and release times. Neglect loss "
        "of these new chains over a short assembly pulse."
    )


message, engaged, precursor, outer = (
    cell.stock(cytosol, "timm21_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
ims, inner, inserted, romo1 = (
    cell.stock(matrix, name, U) for name in (
        "ims_pre_timm21", "sort_bound_timm21", "inserted_timm21", "available_romo1",
    )
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_timm21"),
    TomTransit(pore=tom, cargo=precursor, engaged=outer, delivered=ims).named("timm21_passage"),
    Tim21Insertion(pore=sorting, cargo=ims, engaged=inner, delivered=inserted),
    Allocation(core=inserted, set_available=romo1, competent=lateral).named("timm21_reservation"),
)
# At matched TIMM21 message vary ROMO1. Early import competes
# with COX4I1. Each later lateral allocation reserves one TIMM21
# and ROMO1 with one core that otherwise could augment PAM.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, engaged, precursor, outer, ims, inner, inserted, romo1)
}
