"""R-HSA-8956140. Select free UBD/FAT10 in the cytosol.
doi:10.1038/s41594-025-01527-3 human reconstitution supports
unfolded-domain trapping and delivery without Ub or VCP. Treat
the optional NUB1 cohort as mobile across compartments. Compare
nuclear NEDD8 delivery and ERAD slot access. One FAT10 in held,
docked, engaged and products. One NUB1 in held and docked. Docked
and engaged each occupy one cytosolic proteasome site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_nub1 import shuttle
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShuttleExchange(CoreExchange):
    source = "Assume symmetric 1 T transit for unloaded NUB1 only, as for SCF."


class FatDelivery(Component):
    source = (
        "Borrow NUB1 encounter 1/(U T), escape 0.5/T and proteasome "
        "capture 0.5/(U T). Lump spontaneous partial unfolding into "
        "capture. Assume NUB1 returns 1 T after docking, leaving "
        "FAT10 engaged. Proteasomal energy costs implicit."
    )
    adapter: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    trap = cycle(rate=on * client * adapter,
                 per_cycle=[move(1, client, held), spend(1, adapter)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, client), form(1, adapter)])
    bind = cycle(rate=capture * held * slot,
                 per_cycle=[move(1, held, docked), spend(1, slot)])
    handoff = cycle(rate=release * docked,
                    per_cycle=[move(1, docked, engaged), form(1, adapter)], publish_extent=True)


mobile, fat10, held, docked, engaged, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_nub1", "free_fat10", "nub1_fat10", "proteasome_nub1_fat10",
    "proteasome_engaged_fat10", "fat10_peptide_units",
))
parts: tuple[Component, ...] = (
    ShuttleExchange(cyt=mobile, nuc=shuttle),
    FatDelivery(adapter=mobile, client=fat10, held=held, slot=free, docked=docked, engaged=engaged),
    Access(pool=shuttle).named("nuclear_nub1_access"),
    Access(pool=mobile).named("cytosolic_nub1_access"),
    Access(pool=held).named("nub1_fat10_access"),
    Process(bound=engaged, free=free, products=products).named("process_fat10"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
