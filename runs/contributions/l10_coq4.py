"""Finite pulse of prenylated aromatic rings for respiratory Q synthesis.

R03 Q9Y3A0 GO:0120539 IDA 774310–11, RHEA:81179. Model COQ4 as C1
decarboxylase only. PMID 38295803 suggests coupled oxidative decarboxylation.
Instead borrow the separation of COQ4 and COQ6 activities from reconstructed
metabolon work (PMID 38425362, human COQ6 UniProt Q9Y2Z9). Which catalyst
provides hydroxylation in this cell remains uncertain.

Use the matrix index for the matrix-facing membrane as in l10_respiration.
Follow ring equivalents through the separately owned COQ6 step to oxidized
Q for complex I and ETFDH. All starts and rates illustrative. Buffer protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_idh3 import co2
from runs.contributions.l10_respiration import ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class COQ4Decarboxylation(Component):
    source = (
        "R03 Q9Y3A0 GO:0110142 IPI 774336, active COQ4 within a biosynthetic "
        "complex. Assume low precursor occupancy and 2 T substrate residence "
        "at 1 U active COQ4."
    )
    active: Stock = reads_amount(U)
    benzoate: Stock = reads_amount(U)
    phenol: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    release = cycle(
        rate=activity * active * benzoate,
        per_cycle=[spend(1, benzoate), form(1, phenol), form(1, gas)],
        publish_extent=True,
    )


class QuinoneCompletion(Component):
    source = (
        "PMID 38425362. Lump remaining COQ5/7/3 chemistry and oxidation "
        "into one active late-stage capacity with mean wait 2 T at 1 U. "
        "Counts rings only, downstream methyl donors, oxygen and reducing "
        "equivalents treated as buffered outside the tracked cohorts."
    )
    active: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    finish = flow(source=diol, target=q, rate=activity * active * diol, publish_total=True)


coq4 = cell.stock(matrix, "active_coq4", U)
late = cell.stock(matrix, "late_coq_capacity", U)
benzoate = cell.stock(matrix, "hydroxy_methoxy_decaprenylbenzoate", U)
phenol = cell.stock(matrix, "methoxy_decaprenylphenol", U)
dihydroxy = cell.stock(matrix, "methoxy_decaprenylbenzene_1_4_diol", U)
conversion = COQ4Decarboxylation(active=coq4, benzoate=benzoate, phenol=phenol, gas=co2)
completion = QuinoneCompletion(active=late, diol=dihydroxy, q=ubiquinone)
parts: tuple[Component, ...] = (
    conversion, completion,
    *(part for enzyme in (coq4, late) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume production and assembly balance retirement."),
        degradation(enzyme, 0.1 / T, source="Assume a mean active lifetime of 10 T."),
    )),
)
# Count only intermediates made from this new precursor pulse.
start: dict[Stock, Quantity] = {
    coq4: 1 * U, late: 1 * U, benzoate: 1 * U, phenol: 0 * U, dihydroxy: 0 * U,
}
