"""Q9H892 GO:0070286 and GO:0005737. PMID 31978331, human
respiratory cilia and flagella differ in affected arms. Model only a
TTC12-dependent inner-arm cohort in the motile cilium comparison.
The preloaded motor bypasses maturation. New supply in l12_spokes
enters as precursors and existing loss retires active units.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l12_spokes import precursor, motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArmAssembly(Component):
    source = (
        "Retain the assembly factor. Lump maturation, delivery and docking "
        "into a 1 T mean delay at 1 U TTC12, faster than 20 T arm loss. "
        "Assume no failure clearance during this pulse. No effect on IFT."
    )
    factor: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    maturation = parameter(1 / (U * T), nonnegative=True)
    install = flow(source=pending, target=ready, rate=maturation * factor * pending,
                   publish_total=True)


factor = cell.stock(cytosol, "ttc12_competent", U)
assembly = ArmAssembly(factor=factor, pending=precursor, ready=motor)
supply = synthesis(factor, 0.05 * U / T, source="Assume competent supply balances 1 U.")
loss = degradation(factor, 0.05 / T, source="Borrow 20 T lifetime from arm cohort.")
parts: tuple[Component, ...] = (assembly, supply, loss)
start: dict[Stock, Quantity] = {factor: 1 * U}
