"""P00325. Optional cytosolic beta1 homodimer using free retinol.

PMC2884996 models NADH inhibition of human ADH1B1 retinol oxidation.
MAR03905 adds a finite ethanol cohort to the same sites. PMID 15369820
values for all-trans-4-hydroxyretinol and all-trans-4-oxoretinal concern
different substrates. Assume retinol must dissociate from RBP1. Retinal
then enters the shared reductase pool and NADH is available to LDH.
At fixed free retinol compare retinal supply and DERA condensation.
Each oxidation returns one NADH and preserves the C2 or C20 chain.
Assume trace propanediol during this comparison and buffered H+.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_dera import aldehyde as acetaldehyde
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RedoxRetinolOxidation(Component):
    source = (
        "Assume competing pyridine nucleotides and independent retinol "
        "occupancy at unit U scales. Choose 1/T maximum to match ADH1A "
        "0.25 U/T at unit enzyme, free retinol and NAD without NADH. "
        "Restrict to net oxidation before aldehydes accumulate. "
        "PMC3756590 Table 1 human ADH1B*1 ethanol Km 0.05 mM at "
        "1 mM/U. Assume equal maximal turnover with mutually exclusive "
        "alcohol binding as motivated by PMC2884996. Total hepatocyte "
        "copies (PMID 35579278) do not resolve active beta1 dimers."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _retinol = alcohol / (1 * U)
    _ethanol = c2 / (0.05 * U)
    _sites = turnover * enzyme * oxidized / (1 * U + oxidized + reduced) / (1 + _retinol + _ethanol)
    ethanol_flux = cycle(
        rate=_sites * _ethanol,
        per_cycle=[move(1, c2, short), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=_sites * _retinol,
        per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_adh1b1_dimer", U)
ethanol = cell.stock(cytosol, "ethanol", U)
route = RedoxRetinolOxidation(
    c2=ethanol, short=acetaldehyde,
    enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nad, reduced=nadh,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional beta1 dimer pulse as for ADH1A."),
    degradation(active, 0.1 / T, source="Borrow ADH1A active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, ethanol: 0 * U}
