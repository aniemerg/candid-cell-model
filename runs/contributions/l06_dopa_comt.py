"""MAR06730. Optional soluble COMT alongside TH and DDC.
At matched TH input compare DDC CO2 with retained 3-O-methyl-DOPA
as soluble activity varies. Each diverted L-DOPA keeps its
carboxyl carbon and trades one SAM for SAH. Mg and H+ buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_comt import sam, sah
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_th import dopa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SolubleMethylation(Component):
    source = (
        "PMID 1875781 human GI soluble COMT apparent L-DOPA Km "
        "300–600 µM. Extrapolate midpoint to this cohort using "
        "l07_comt 3.1 µM/U. Borrow membrane SAM midpoint 1 U and "
        "1/T turnover, separable saturation at low other catechols. "
        "Select meta product only. Tissue rates per mg do not give kcat."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter((450 / 3.1) * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    methylate = cycle(
        rate=turnover * enzyme * substrate / (half + substrate) * donor / (1 * U + donor),
        per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_soluble_comt", U)
product = cell.stock(cytosol, "3_o_methyl_l_dopa", U)
parts: tuple[Component, ...] = (
    Access(pool=dopa).named("cytosolic_l_dopa_access"),
    SolubleMethylation(enzyme=enzyme, substrate=dopa, product=product, donor=sam, spent=sah),
    synthesis(enzyme, 0 * U / T, source="Optional soluble cohort alongside TH."),
    degradation(enzyme, 0.1 / T, source="Assume membrane cohort lifetime 10 T, no hepatocyte conversion."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, product: 0 * U}
