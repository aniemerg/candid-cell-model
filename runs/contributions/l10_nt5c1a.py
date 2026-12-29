"""Q9BXI3 RHEA:27718. Optional muscle cN-I under an ADP pulse.

PMID 11133996, recombinant human cytosolic nucleotidase I. IMP Km
12.11 mM and Vmax 33.2 µmol/min/mg per UniProt. Use 121.1 U IMP
at l10_nt5c2's 100 µM/U, which keeps the lower affinity of cN-I
explicit. Model ADP-dependent activity alongside ATP-sensitive NT5C2.
Both draw IMP from IMPDH1 and produce inosine available to PNP or ENT1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_ada2 import inside
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleNucleotidase(Component):
    source = (
        "ADP supports maximal activity. Assume 1 U ADP midpoint and "
        "resolve only that increment with Mg and water buffered. "
        "Use NT5C2 1/T plateau without converting mass-specific Vmax."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * signal / (1 * U + signal) * substrate / (121.1 * U + substrate),
        per_cycle=[move(1, substrate, product), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nt5c1a", U)
reaction = MuscleNucleotidase(
    enzyme=active, signal=adp_c, substrate=imp, product=inside, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional pulse of muscle enzyme."),
    degradation(active, 0.05 / T, source="Borrow NT5C2 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
