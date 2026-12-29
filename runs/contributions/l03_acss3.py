"""Q9H6R3 RHEA:20373. PMID 28003429 reports Km 0.19 mM for
propionate with purified recombinant rat ACSS3. Borrow for human
matrix enzyme at illustrative 1 mM/U propionate. Follow a short
hepatic propionate pulse already accessible in the matrix.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PropionateActivation(Component):
    source = (
        "Q9H6R3. Assume independent ATP and CoA half responses at "
        "1 U each and 2/T maximal turnover. Unit acid and CoA with "
        "3 U ATP give about 0.63 U/T per U enzyme, close to PCC."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(0.19 * U, nonnegative=True)
    activate = cycle(
        rate=turnover * enzyme * acid / (half + acid) * free / (1 * U + free)
             * atp / (1 * U + atp),
        per_cycle=[spend(1, acid), move(1, free, acyl), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_acss3", U)
acid = cell.stock(matrix, "propionate", U)
parts: tuple[Component, ...] = (
    PropionateActivation(enzyme=active, acid=acid, free=coa, acyl=propionyl,
                         atp=atp_m, amp=amp, ppi=ppi),
    synthesis(active, 0.05 * U / T, source="Assume unit mature enzyme delivery balance."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime without hour mapping."),
)
# Replace propionyl-CoA input by free propionate and matched CoA.
# Each activation adds one PCC substrate and one AMP before carboxylation.
start: dict[Stock, Quantity] = {active: 1 * U, acid: 0 * U}
