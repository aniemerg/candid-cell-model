"""O15460 RHEA:18945. ER collagen prolyl 4-hydroxylase II.

PMID 9211872, recombinant human type II tetramer, apparent Km 22 µM
for 2-oxoglutarate. Each active unit contains two P4HA2 and two P4HB
subunits. Count one remaining accessible proline per additional
procollagen I equivalent before the FKBP10 stage. This selected
cohort tracks only successful completion. Existing immature input
does not require processing here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_fkbp10 import immature
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeIIProlylHydroxylase(Component):
    source = (
        "Match P3H2 0.5/T hazard at unit inputs per tetramer, absorbing "
        "both active sites. Use 1 U half scale without volume conversion. "
        "Rapid ER metabolite exchange, available iron and ascorbate "
        "maintenance implicit as in P3H2."
    )
    enzyme: Stock = reads_amount(U)
    proline: Stock = reads_amount(U)
    hydroxyproline: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    modify = cycle(
        rate=activity * enzyme * proline * oxygen * donor / (half + donor),
        per_cycle=[move(1, proline, hydroxyproline), move(1, donor, succinate),
                   spend(1, oxygen), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_p4ha2_p4hb_tetramer", U)
precursor = cell.stock(cytosol, "procollagen_i_available_proline", U)
parts: tuple[Component, ...] = (
    TypeIIProlylHydroxylase(enzyme=active, proline=precursor, hydroxyproline=immature,
                            donor=keto, oxygen=oxygen, succinate=succinate, gas=gas),
    synthesis(active, 0.05 * U / T, source="Assume tetramer assembly balances 1 U."),
    degradation(active, 0.05 / T, source="Borrow P3H2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U}
