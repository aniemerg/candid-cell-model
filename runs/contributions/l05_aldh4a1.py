"""Proline-derived carbon joins the matrix glutamate pool used by EARS2.

P30038 GO:0003842 and GO:0004029. Human ALDH4A1 UniProt P30038
Function and EC 1.2.1.88 support net oxidation of glutamate gamma-
semialdehyde. Treat P5C and the open aldehyde as one rapidly equilibrating
pool. The effective coefficient includes the open fraction. Restrict to
NAD+, with water and protons buffered. No independent glutamate pool
for acetylation. The two matrix charging routes see the same product.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_oxidation import nad, nadh


class P5COxidation(Component):
    source = (
        "P30038. Assume a dilute pulse with 0.5/T fractional oxidation "
        "at unit active enzyme and NAD+, comparable to matrix NAD use."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * precursor * oxidized,
        per_cycle=[spend(1, precursor), spend(1, oxidized), form(1, product), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_aldh4a1", U)
p5c = cell.stock(matrix, "p5c_and_glutamate_semialdehyde", U)
oxidation = P5COxidation(enzyme=active, precursor=p5c, oxidized=nad, reduced=nadh, product=glutamate)
supply = synthesis(active, 0.1 * U / T, source="Assume steady matrix import at 1 U.")
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime, longer than substrate use.")
parts: tuple[Component, ...] = (supply, loss, oxidation)
# Pulse the precursor explicitly to isolate competition for matrix NAD+.
start: dict[Stock, Quantity] = {active: 1 * U, p5c: 0 * U}
