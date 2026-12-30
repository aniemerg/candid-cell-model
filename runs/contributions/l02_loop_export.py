"""R-HSA-915148. A folded ER loop reporter enters Golgi processing.

Select a fully export-competent cohort for this pulse. Absence of
glucose alone is insufficient to infer native structure. Assume one
Man9 site per chain, one coat slot, no prior mannose trimming and
no additional receptor requirement. Resolve the B-arm cut by MAN1B1
as in l02_man1b1, keeping this cargo distinct from escapees for COPI.
NCBI Gene 4121 MAN1A1 and PMC5939069 motivate grouping the remaining
three terminal mannoses before MGAT1. No direct release to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_loop_ganab import g0 as deglucosylated
from runs.contributions.l02_man1b1 import MannoseCut, golgi_sugar, man1b1
from runs.contributions.l02_mgat1 import m5
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CisGolgiMannose(Component):
    source = (
        "Borrow MAN1B1 unit encounter per terminal cut. Assume dilute "
        "substrate and group three successive cuts into one 3 T delay "
        "at unit MAN1A1. Water and calcium buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activity = parameter((1 / 3) / (U * T), nonnegative=True)
    trim = cycle(rate=activity * substrate * enzyme,
                 per_cycle=[move(1, substrate, product), form(3, sugar)], publish_extent=True)


loaded = cell.stock(cytosol, "copii_loop_m9", U)
outbound = cell.stock(cytosol, "outbound_loop_m9", U)
nine = golgi_stock("protein_loop_m9")
eight = golgi_stock("protein_loop_m8b")
active = golgi_stock("active_man1a1")
parts: tuple[Component, ...] = (
    Budding(cargo=deglucosylated, capacity=free, loaded=loaded, outbound=outbound,
            arrived=nine).named("folded_loop_export"),
    MannoseCut(enzyme=man1b1, substrate=nine, product=eight, mannose=golgi_sugar).named("loop_m9_cut"),
    # MAN1B1 here and MAN1C1 in l02_man1c1 both draw on Golgi Man9.
    Access(pool=nine).named("loop_m9_partition"),
    CisGolgiMannose(enzyme=active, substrate=eight, product=m5, sugar=golgi_sugar),
    synthesis(active, 0.05 * U / T, source="Assume unit steady enzyme like MGAT1."),
    degradation(active, 0.05 / T, source="Borrow MGAT1 mean lifetime of 20 T."),
)
# Compare G0 versus bisected hybrid under matched OST input. Count
# four mannoses per completed Man5 and two more after MAN2A passage.
# MGAT1.primed now feeds both bisection and the medial enzymes.
start: dict[Stock, Quantity] = {loaded: 0 * U, outbound: 0 * U, nine: 0 * U, eight: 0 * U, active: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_man1a1 = measured_lifetime("MAN1A1", active)
parts = life_man1a1.renew(parts)
start.update(life_man1a1.start)
