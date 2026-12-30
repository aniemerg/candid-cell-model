"""R03 P40926 260776-78. Resolve both directions of matrix MDH2.

https://pmc.ncbi.nlm.nih.gov/articles/PMC11461317/ gives transformed
Keq = 2.9e-5 for malate oxidation at pH 7.0, 38 C, ionic strength
0.25 M and 1 mM Mg2+. Borrow this reference condition, buffering H+.
Use the ratio of free amounts in one volume as an activity ratio.
The intrinsic flux ratio excludes capacity constraints from other users.
A high malate pulse alone need not make this a net OAA source.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_slc25a1 import malate_m as malate
from runs.contributions.l03_pdk4 import oxaloacetate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixMalateExchange(Component):
    source = (
        "P40926 GO:0030060. Dilute reversible mass action. Borrow the "
        "illustrative GOT2 scale for reduction. Matrix NADH is shared "
        "with complex I under a synthetic 2/T availability ceiling."
    )
    enzyme: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    reverse = parameter(0.5 / (U * U * T), nonnegative=True)
    equilibrium = parameter(0.000029, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    malate_access = share(malate, capacity=ceiling * malate, grant=proportional)
    access = share(reduced, capacity=ceiling * reduced, grant=proportional)
    oxidize = cycle(rate=equilibrium * reverse * enzyme * malate * oxidized,
                    per_cycle=[spend(1, malate), spend(1, oxidized), form(1, oaa), form(1, reduced)],
                    publish_extent=True)
    reduce = cycle(rate=reverse * enzyme * oaa * reduced,
                   per_cycle=[spend(1, oaa), spend(1, reduced), form(1, malate), form(1, oxidized)],
                   publish_extent=True)


active = cell.stock(matrix, "active_mdh2", U)
exchange = MatrixMalateExchange(enzyme=active, malate=malate, oaa=oxaloacetate,
                                oxidized=nad, reduced=nadh)
# Measured: non-dividing primary human hepatocyte MDH2 half-lives 106.421
# and 103.49 h (Mathieson et al., PMID 29449567, row 2600, gene-level).
# Mean on a 10 min per T clock, replacing a borrowed 20 T GOT2 lifetime.
# UniProt P40926 calls MDH2 a homodimer; dimer closure is not resolved
# here, so one U is one working dimer as before.
retirement = 0.693147 / (104.9555 * 6 * T)
# MDH2 forms a 2-chain enzyme. Mature MDH2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
mdh2_assembly = homomer(
    "MDH2", matrix, active, ((1, 1, 2),),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P40926 (MDH2), RHEA:21432. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(mdh2_assembly.chain, retirement * (1 * U), source="Assume balanced delivery of active matrix MDH2.")
loss = degradation(active, retirement, source="Measured hepatocyte half-life, PMID 29449567 row 2600.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Matrix malate arrives by SLC25A1 exchange or OAA reduction.
start: dict[Stock, Quantity] = {active: 1 * U}
parts = (*parts, *mdh2_assembly.parts)
start.update(mdh2_assembly.start)
