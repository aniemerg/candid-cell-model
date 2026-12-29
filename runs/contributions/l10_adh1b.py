"""P00325. Optional cytosolic beta1 homodimer using free retinol.

PMC2884996 models NADH inhibition of human ADH1B1 retinol oxidation.
Use the redox dependence alone, excluding other alcohols. PMID 15369820
values for all-trans-4-hydroxyretinol and all-trans-4-oxoretinal concern
different substrates. Assume retinol must dissociate from RBP1. Retinal
then enters the shared reductase pool and NADH is available to LDH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RedoxRetinolOxidation(Component):
    source = (
        "Assume competing pyridine nucleotides and independent retinol "
        "occupancy at unit U scales. Choose 1/T maximum to match ADH1A "
        "0.25 U/T at unit enzyme, free retinol and NAD without NADH. "
        "Restrict to net oxidation before retinal accumulation."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * enzyme * alcohol / (1 * U + alcohol)
        * oxidized / (1 * U + oxidized + reduced),
        per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_adh1b1_dimer", U)
route = RedoxRetinolOxidation(
    enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nad, reduced=nadh,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional beta1 dimer pulse as for ADH1A."),
    degradation(active, 0.1 / T, source="Borrow ADH1A active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
