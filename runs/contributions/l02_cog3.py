"""PMID 24806965 supports TMEM115 interaction with COG. Use
l08_tmem115 recruitment of intact tether. No separate free COG3
contact assigned. doi:10.1016/j.febslet.2009.10.083 describes
COG1-4 and COG5-8 lobes. Require one COG3 to complete each lobe A.

Replace part of the preassembled input with matched subunits.
Compare TMEM115-supported retrieval and Rab6A-dependent tethering
at fixed lobe B. Count COG3 in lobe A, free tether and all occupied
tethers including TMEM115 and trans-SNARE complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cog import cog
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CogLobes(Component):
    source = (
        "Assume COG2 and COG4 available with COG1 as one partner set. "
        "Recruit before lobe B, with stable 1/(U T) association as "
        "for Rab6A capture. Count one working site per octamer."
    )
    third: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * third * partners,
                 per_cycle=[move(1, third, first), spend(1, partners)])
    complete = cycle(rate=binding * first * second,
                     per_cycle=[move(1, first, tether), spend(1, second)], publish_extent=True)


third, partners, first, second = states = tuple(cell.stock(cytosol, label, U) for label in (
    "golgi_free_cog3", "golgi_cog1_2_4_sets", "golgi_cog_lobe_a", "golgi_cog_lobe_b",
))
parts: tuple[Component, ...] = (
    CogLobes(third=third, partners=partners, first=first, second=second, tether=cog),
    Access(pool=third).named("cog3_free_access"),
    synthesis(third, 0 * U / T, source="Optional effective COG3 supply."),
    degradation(third, 0.05 / T, source="Assume 20 T free lifetime versus 1 T assembly."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
