"""P48735 RHEA:19629, human matrix NADP-dependent isocitrate oxidation.

PMID 22416140 apparent Km 3.1 micromolar NADP+ and 6 micromolar
isocitrate. Retain their ratio using a common synthetic 1 U isocitrate
midpoint, without fitting absolute matrix concentrations. Compare
oxidative pulses, with bicarbonate fixation and reductive carboxylation
outside this approximation. ACO2 supplies shared D-threo-isocitrate.
IDH3 makes NADH while IDH2 returns NADPH for P5CS and FDXR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l10_idh3 import isocitrate, alpha_ketoglutarate, co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixNadpIsocitrate(Component):
    source = (
        "Assume buffered divalent metal and independent occupancy. "
        "Use 1/T maximal turnover per active dimer for 0.25 U/T at "
        "unit enzyme and both midpoints, matching the GLUD1 scale."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    midpoint = parameter((3.1 / 6) * U, within=(0.001, 1000))
    convert = cycle(
        rate=turnover * dimer * substrate / (1 * U + substrate) * acceptor / (midpoint + acceptor),
        per_cycle=[spend(1, substrate), spend(1, acceptor), form(1, product),
                   form(1, reduced), form(1, gas)], publish_extent=True,
    )


active = cell.stock(matrix, "active_idh2_dimer", U)
reaction = MatrixNadpIsocitrate(dimer=active, substrate=isocitrate, acceptor=nadp,
                                product=alpha_ketoglutarate, reduced=nadph, gas=co2)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Balance 1 U imported and assembled dimer."),
    degradation(active, 0.05 / T, source="Borrow GLUD1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
