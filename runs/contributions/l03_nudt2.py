"""P50583 RHEA:22484, Reactome R-HSA-5696197. Use the human
event's explicit matrix participants, consistent with guanine
balance. The prose mentions adenylates and the GO summary says
symmetric. Neither describes this GMP + GTP split. Include only a
conditional mitochondrial fraction with substrate already present.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_rexo2 import gmp
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DiguanosineHydrolysis(Component):
    source = "Assume permissive Mg and buffered protons and water. Borrow HINT2 unit midpoint and turnover."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=k * enzyme * substrate / (1 * U + substrate),
                      per_cycle=[spend(1, substrate), form(1, mono), form(1, tri)],
                      publish_extent=True)


active = cell.stock(matrix, "active_nudt2", U)
gp4g = cell.stock(matrix, "gp4g", U)
parts: tuple[Component, ...] = (
    DiguanosineHydrolysis(enzyme=active, substrate=gp4g, mono=gmp, tri=gtp),
    synthesis(active, 0 * U / T, source="Optional matrix enzyme pulse."),
    degradation(active, 0.05 / T, source="Assume illustrative 20 T lifetime."),
)
# Vary NUDT2 at fixed GP4G with limiting GTP for TUFM capture.
# Two guanines and four phosphates remain per consumed GP4G.
start: dict[Stock, Quantity] = {active: 0 * U, gp4g: 0 * U}
