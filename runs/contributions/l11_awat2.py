"""Optional ER AWAT2 alongside LRAT.

Compare LRAT-derived LPC and total ester with AWAT2 absent. One free
all-trans-retinol and one C16 acyl unit enter each new ester and one
CoA returns. The shared ester pool does not distinguish acyl chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l11_rbp1 import retinol, ester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RetinolAcylation(Component):
    source = (
        "Q6E213 RHEA:11488, PMID 24799687 MFAT isomer comparison. "
        "Select the weaker all-trans route in the absence of 11-cis "
        "retinoid. Reported apparent Km 24.8 micromolar and Vmax "
        "148 pmol/min/mg for all-trans-retinol in vitro. Active fraction "
        "and retinol partition unknown. Assume a 1 U accessible midpoint "
        "and 0.25/T maximal turnover at unit palmitoyl-CoA, slower than "
        "nominal unit LRAT handoff. Assume cytosolic ER face access to "
        "free alcohol only and no direct RBP1 transfer."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * acyl * alcohol / (alcohol + 1 * U),
                     per_cycle=[move(1, alcohol, product), move(1, acyl, released)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_awat2", U)
route = RetinolAcylation(enzyme=enzyme, alcohol=retinol, acyl=acyl_c, product=ester, released=coa)
supply = synthesis(enzyme, 0 * U / T, source="Optional ER enzyme pulse only.")
loss = degradation(enzyme, 0.05 / T, source="Borrow GPAT3 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
