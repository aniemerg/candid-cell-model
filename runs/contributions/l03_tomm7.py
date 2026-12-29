"""Q9P0U1. Human TOM core dimer doi:10.1038/s41421-020-00198-2
and PMID 24270810 on TOMM7-dependent PINK1 stabilization. Only
count fully equipped additional sites here. Alternative TOMM7-poor
assemblies and basal transit through those assemblies remain unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_samm50 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmallTomSet(Component):
    source = (
        "One each of membrane TOMM5, TOMM6 and TOMM7 per barrel. "
        "Reserve each triplet for assembly without asserting a stable "
        "trimer. At unit stocks match TOMM22 assembly with a 1 T "
        "encounter. Neglect new delivery and loss over this interval."
    )
    fifth: Stock = reads_amount(U)
    sixth: Stock = reads_amount(U)
    seventh: Stock = reads_amount(U)
    reserved: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    reserve = cycle(rate=k * fifth * sixth * seventh,
                    per_cycle=[spend(1, fifth), spend(1, sixth), spend(1, seventh), form(1, reserved)],
                    publish_extent=True)


fifth, sixth, seventh = (
    cell.stock(cytosol, "membrane_tomm" + n + "_unpaired", U) for n in ("5", "6", "7")
)
parts: tuple[Component, ...] = (
    SmallTomSet(fifth=fifth, sixth=sixth, seventh=seventh, reserved=rest),
)
# Start without preallocated small sets and vary TOMM7 at fixed
# TOMM5/6, barrel and VDAC2. Compare retained PINK1 arrays. Count
# two copies per new array in addition to free and transit forms.
start: dict[Stock, Quantity] = {s: 0 * U for s in (fifth, sixth, seventh)}
