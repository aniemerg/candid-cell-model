"""MAR20177, PMID 3718468. Purified BCODH gave apparent
2-oxobutyrate Km 26 micromolar and Vmax 38 percent of the
3-methyl-2-oxobutanoate reference. Rat liver mitochondrial
extracts also support PDH activity. Select just BCKDH here.
MAR03800. PMID 1156402 supports 2-oxobutyrate exchange
with pyruvate in isolated mitochondria. Assign this mode to
human MPC1:MPC2 as a hypothesis. Do not infer exclusivity.
Use the CTH/SDS supply and allocation to GPT from l10_gpt_c4.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l03_bckdha import active, spent, co2, coa
from runs.contributions.l03_pdk4 import mpc, substrate as matrix_pyruvate, ims_pyruvate as pyruvate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair
from runs.contributions.l06_cth import ketoacid
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class KetoacidExchange(ReversiblePair):
    source = (
        "Assume symmetric 1/(U² T) exchange under low occupancy. "
        "Each monocarboxylate carries a proton in opposite directions "
        "so this mode does not consume gradient. Cytosolic uptake "
        "by the ordinary MPC cycle can replenish matrix pyruvate."
    )


class PropionylArm(Component):
    source = (
        "At unit CoA and NAD the last three stages together take "
        "1.5 T as in l03_bckdha. Assign the lower capacity to E1. "
        "Use 2 T / 0.38 - 1.5 T for saturated E1 waiting time. "
        "Scale the entry half response by total/entry wait so the "
        "isolated cycle has apparent Km 0.26 U at 100 micromolar/U. "
        "Assume fixed matrix ketoacid and no "
        "regulation or competition in this reference calculation."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    thdp: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    half = parameter(0.364 * U, within=(0.001, 1000))
    e1 = parameter(0.266 / T, nonnegative=True)
    loading = parameter(2 / T, nonnegative=True)
    e2 = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=e1 * enzyme * substrate / (half + substrate),
                    per_cycle=[move(1, enzyme, thdp), spend(1, substrate), form(1, gas)],
                    publish_extent=True)
    load = cycle(rate=loading * thdp, per_cycle=[move(1, thdp, arm)], publish_extent=True)
    transfer = cycle(rate=e2 * arm * free,
                     per_cycle=[move(1, arm, dithiol), move(1, free, ester)], publish_extent=True)


inside = cell.stock(matrix, "oxobutanoate", U)
exchange = KetoacidExchange(sites=mpc, left=ketoacid, cosubstrate=matrix_pyruvate,
                            right=inside, coproduct=pyruvate)
adduct = cell.stock(matrix, "bckdh_hydroxypropyl_thdp", U)
arm = cell.stock(matrix, "bckdh_propionyl_dihydrolipoyl", U)
route = PropionylArm(enzyme=active, substrate=inside, thdp=adduct, arm=arm, dithiol=spent,
                     gas=co2, free=coa, ester=propionyl)
# At matched CTH input compare valine oxidation and PCC flux.
# Each C4 captured gives CO2 and C3 on E1, DBT or CoA. E3 in
# l03_bckdha returns one unit per NADH after any DBT transfer.
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    exchange, route, Access(pool=inside).named("matrix_oxobutanoate_access"),
    SharedDraw(pool=arm).named("mitochondrial_matrix_bckdh_propionyl_dihydrolipoyl_shared_draw"),
)
start: dict[Stock, Quantity] = {inside: 0 * U, adduct: 0 * U, arm: 0 * U}
