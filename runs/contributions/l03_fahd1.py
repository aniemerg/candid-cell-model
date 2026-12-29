"""Matrix FAHD1 competes with citrate synthase and feeds PDC.

R03 Q6P587 rows 489699-700. Purified human FAHD1, direct assay in
https://pmc.ncbi.nlm.nih.gov/articles/PMC4358102/ gave Km 32 micromolar
and Vmax 0.21 micromol/min/mg. Use only the saturation scale, assuming
1 U of this oxaloacetate pulse corresponds to 100 micromolar locally.
No enzyme mass or minute-to-T calibration. Treat available OAA as keto, buffer metal
and protons and omit spontaneous decay and alternative substrates.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_pdk4 import oxaloacetate, substrate
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OxaloacetateDecarboxylation(Component):
    source = (
        "Q6P587 GO:0008948. Assume activity at saturation on the 4 T pulse "
        "scale and a joint 2/T availability ceiling for matrix OAA consumers."
    )
    enzyme: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(0.25 / T, nonnegative=True)
    km = parameter(0.32 * U, nonnegative=True)
    availability = parameter(2 / T, nonnegative=True)
    sharing = share(oaa, capacity=availability * oaa, grant=proportional)
    split = cycle(
        rate=turnover * enzyme * oaa / (km + oaa),
        per_cycle=[spend(1, oaa), form(1, pyruvate), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_fahd1", U)
reaction = OxaloacetateDecarboxylation(enzyme=active, oaa=oxaloacetate, pyruvate=substrate, gas=co2)
supply = synthesis(active, 0.05 * U / T, source="Assume steady delivery of mature matrix FAHD1.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative PDK4 20 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}  # synthetic steady state
