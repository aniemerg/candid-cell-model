"""Q9BY32 RHEA:29399. A cytosolic ribo-ITP pulse enters IMP salvage.

PMID 11278832 recombinant human enzyme, ITP Km 0.51 mM. Use 5.1 U
at 100 µM/U following l10_nt5c2. The separate 0.31 mM value applies
to dITP. Retain one phosphate and the purine on IMP, with the other
two phosphates released together. IMPDH1 and nucleotidases now draw
on the additional IMP. Water, protons and Mg availability buffered.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InosineTriphosphatase(Component):
    source = (
        "Assume 1/T maximal turnover at saturating ITP as for NT5C2. "
        "Follow pre-existing ITP without a continuous synthesis flux."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    recover = cycle(
        rate=turnover * enzyme * substrate / (5.1 * U + substrate),
        per_cycle=[spend(1, substrate), form(1, product), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_itpa", U)
itp = cell.stock(cytosol, "itp", U)
reaction = InosineTriphosphatase(enzyme=active, substrate=itp, product=imp, released=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, itp: 0 * U}
