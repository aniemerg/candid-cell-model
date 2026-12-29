"""Q9P0U1. Human TOM core dimer doi:10.1038/s41421-020-00198-2
and PMID 24270810 on TOMM7-dependent PINK1 stabilization. Only
count fully equipped additional sites here. Alternative TOMM7-poor
assemblies and basal transit through those assemblies remain unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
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
class SmallTomInsertion(Component):
    source = (
        "Q96B49 PMIDs 18331822 and 40080546. Newly translated "
        "TOMM6 reaches the outer membrane before incorporation "
        "into the TOM complex. Assume 1 T delivery as for TOM "
        "transit without specifying an insertase or pore entry."
    )
    cargo: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    target = flow(source=cargo, target=inserted, rate=rate * cargo, publish_total=True)


message, inactive, engaged, cargo = (
    cell.stock(cytosol, "tomm6_" + name, U) for name in ("mrna", "inactive", "ribosomes", "cargo")
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_tomm6"),
    tr.MessageDecay(message=message, inactive=inactive).named("tomm6_decay"),
    SmallTomInsertion(cargo=cargo, inserted=sixth),
    SmallTomSet(fifth=fifth, sixth=sixth, seventh=seventh, reserved=rest),
)
# Start without preallocated small sets and vary TOMM7 at fixed
# TOMM5/6, barrel and VDAC2. Compare retained PINK1 arrays. Count
# two copies per new array in addition to free and transit forms.
start: dict[Stock, Quantity] = {s: 0 * U for s in (fifth, sixth, seventh)}
# At equal fifth and seventh pulses compare translation with
# preinserted sixth. Cytosolic ribosome competition precedes
# TOM expansion. Count free cargo in addition to membrane copies.
start.update({s: 0 * U for s in (message, inactive, engaged, cargo)})
