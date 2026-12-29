"""Human-GEM 2.2.0 MAR04170 (CC BY 4.0), P30793.
Vary effective nuclear entry at matched GCH1 and GFRP with
cytosolic feedback. Compare formate and PTS supply, counting
one GTP per C1 plus C9 pair. Account for each catalytic site
through both bound intermediates and its free and inhibited
cytosolic forms. Assume GFRP access only outside the nucleus.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l10_pts as ref
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NuclearEntry(Component):
    source = (
        "PMC2798731 mammalian nuclear GCH1 activity supports a "
        "conditional human cohort. Assume exchange of free mature "
        "site equivalents, 5 T nuclear residence and 10:1 outside "
        "to inside free ratio at balance. Reuse l10_pts three-stage "
        "turnover with water buffered. Assume rapid small solute "
        "exchange through nuclear pores and return before turnover."
    )
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    deformylated: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    entry = parameter(0.02 / T, nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    enter = flow(source=outer, target=inner, rate=entry * outer)
    leave = flow(source=inner, target=outer, rate=release * inner)
    open_ring = cycle(rate=3 * ref.route.entry * inner * nucleotide / (3 * U + nucleotide),
                      per_cycle=[spend(1, inner), move(1, nucleotide, opened)], publish_extent=True)
    release_formate = cycle(rate=3 * ref.route.entry * opened,
                            per_cycle=[move(1, opened, deformylated), form(1, carbon)], publish_extent=True)
    close_ring = cycle(rate=3 * ref.route.entry * deformylated,
                       per_cycle=[move(1, deformylated, intermediate), form(1, inner)], publish_extent=True)


active, opened, deformylated = states = tuple(cell.stock(nucleus, name, U) for name in (
    "active_gch1", "gch1_formamidopyrimidine_triphosphate", "gch1_diaminopyrimidine_triphosphate",
))
parts: tuple[Component, ...] = (
    NuclearEntry(outer=ref.gch1, inner=active, nucleotide=ref.gtp, opened=opened,
                 deformylated=deformylated, carbon=ref.formate, intermediate=ref.dhntp),
    Access(pool=active).named("nuclear_gch1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
