"""P05388. Resolve the stalk on the existing NMD3:DUSP12 particle.

PMC2925414 Fig 3, HeLa recycling and yeast ordering motivate P0
replacement after MRTO4 displacement. PMID 22135285 specifies two
P1/P2 dimers per P0. Treat both binding sites as accessible before
LSG1 processing in this cohort. Compare at matched DUSP12 occupancy
and P0, setting l05_rpl12.parts[0].release to zero for exclusively
resolved assembly. The buffered exchange remains available otherwise.

Each intermediate holds uL11, one 60S set, NMD3 and P0. Count one
heterodimer in single and two in each completed particle. P0 returns
no free P protein on completion. The same dimer reserve services
P0-bearing 80S particles in l06_rplp1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_rpl12 as earlier, l06_rplp1 as stalk
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pre60SStalk(Component):
    source = (
        "Opt in by assigning a nonzero exchange coefficient in /(U T) "
        "from the buffered route, conserving total P0 capture demand. "
        "Use the same two-site encounter law as late stalk completion."
    )
    held: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    p0: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    exchange = parameter(0 / (U * T), nonnegative=True)
    insert = cycle(rate=exchange * held * p0,
                   per_cycle=[move(1, held, bare), spend(1, p0), form(1, phosphatase)])
    first = cycle(rate=2 * stalk.parts[0].capture * bare * pair,
                  per_cycle=[move(1, bare, single), spend(1, pair)])
    second = cycle(rate=stalk.parts[0].capture * single * pair,
                   per_cycle=[move(1, single, ready), spend(1, pair)], publish_extent=True)


bare = cell.stock(cytosol, "nmd3_ul11_p0", U)
single = cell.stock(cytosol, "nmd3_ul11_p0_p1_p2", U)
route = Pre60SStalk(held=earlier.held, phosphatase=earlier.enzyme, p0=earlier.p0,
                    pair=stalk.pair, bare=bare, single=single, ready=earlier.particle)
parts: tuple[Component, ...] = (route, Access(pool=earlier.held).named("dusp12_pre60s_access"))
start: dict[Stock, Quantity] = {bare: 0 * U, single: 0 * U}
