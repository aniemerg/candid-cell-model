"""Compare VHL-Elongin occupancy at fixed HIF2A input and EGLN1
while varying SVCT uptake and EGLN2. Both routes mark the same
coarse proline state once, releasing one CO2 and one succinate each.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import keto, gas, succinate
from runs.contributions.l06_egln1 import marked, target
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_svct1 import inside
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearPHD1(Component):
    source = (
        "Q96KS0 RHEA:63484, PMID 15247232 PHD isoforms regulate HIF2A. "
        "Pool site preferences into one accessible VHL signal. UniProt "
        "ascorbate 50 uM and ferrous iron 1 uM at pH 7.5, 37 C cite "
        "PMID 15925519 on rat PHD1 and HIF1A with human comparison. "
        "Use illustrative 1 U ascorbate midpoint instead. Assume rapid "
        "nuclear exchange, reduced cofactor maintained during coupled "
        "turnover, iron already loaded. Borrow EGLN1 substrate scales."
    )
    enzyme: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    hydroxyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydroxylate = cycle(
        rate=turnover * enzyme * (target / (target + 1 * U)) * (keto / (keto + 1 * U))
             * (oxygen / (oxygen + 1 * U)) * (vitamin / (vitamin + half)),
        per_cycle=[move(1, target, hydroxyl), move(1, keto, succinate), spend(1, oxygen),
                   form(1, gas)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_egln2", U)
parts: tuple[Component, ...] = (
    NuclearPHD1(enzyme=active, target=target, hydroxyl=marked, oxygen=oxygen,
                keto=keto, succinate=succinate, gas=gas, vitamin=inside),
    Access(pool=target).named("hif2a_proline_access"),
    synthesis(active, 0 * U / T, source="Optional nuclear iron-loaded cohort."),
    degradation(active, 0.05 / T, source="Borrow 20 T EGLN1 mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
