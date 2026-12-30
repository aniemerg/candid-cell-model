"""Q6NUM9 R-HSA-8956427, inferred from mouse RETSAT (PMID 15358783).
Use RHEA:19193 in the reductive direction. The effective two-electron
donor remains unidentified, so supply a finite AH2 cohort without
assigning NADH or NADPH. Hold free plus RBP1-bound, esterified and
saturated retinoid together in the local balance, including input from
RDH enzymes. No downstream signaling assigned to dihydroretinol.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinolSaturation(Component):
    source = (
        "Only free all-trans-retinol accesses ER-bound enzyme. Assume "
        "1 U half scales and 1/T maximum as for the ER reductase pulse. "
        "One AH2 oxidation supplies one double bond reduction."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    reduce = cycle(
        rate=turnover * enzyme * free / (1 * U + free) * donor / (1 * U + donor),
        per_cycle=[move(1, free, saturated), move(1, donor, spent)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_retsat", U)
saturated = cell.stock(cytosol, "all_trans_13_14_dihydroretinol", U)
donor = cell.stock(cytosol, "retsat_available_ah2", U)
spent = cell.stock(cytosol, "retsat_oxidized_a", U)
reaction = RetinolSaturation(enzyme=active, free=retinol, saturated=saturated, donor=donor, spent=spent)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, saturated: 0 * U, donor: 0 * U, spent: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_retsat = measured_lifetime("RETSAT", active)
parts = life_retsat.renew(parts)
start.update(life_retsat.start)
