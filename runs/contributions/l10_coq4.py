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
from runs.contributions import l02_pyurf as chaperone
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


class ChaperonedRetirement(Component):
    source = (
        "Measured, PMID 35614220 (Rensvold et al. 2022 Nature, HAP1 CRISPR "
        "knockout multiomics): PYURF is an S-adenosylmethionine-dependent "
        "methyltransferase chaperone that supports coenzyme Q biosynthesis as "
        "well as complex I assembly, and its loss leaves a multisystemic "
        "mitochondrial disorder. COQ5 is one of the SAM-dependent "
        "methyltransferases lumped into the late capacity above, so free "
        "matrix PYURF (owned by l02_pyurf, which also serves NDUFAF5) spares "
        "existing capacity here rather than creating it; the two clients "
        "therefore compete for one chaperone pool. Borrowed: the 0.1/T hazard "
        "and 10 T mean lifetime previously assumed for this lumped capacity, "
        "kept as the unprotected ceiling so earlier illustrative runs are "
        "unchanged while free PYURF is zero. Measured COQ5 half-lives in "
        "non-dividing primary human hepatocytes are 62.218 and 67.190 h "
        "(Mathieson PMID:29449567, Data 2, row 988) - far longer than 10 T at "
        "10 min per T - so the lumped hazard stands for assembly and partner "
        "loss, not for COQ5 chain decay, and is not replaced by it here. "
        "Assumed: the 0.5 U support midpoint and that chaperone support can "
        "remove at most 0.6 of the hazard. Implemented, not executed."
    )
    unit: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    hazard = parameter(0.1 / T, nonnegative=True)
    half = parameter(0.5 * U, nonnegative=True)
    protection = parameter(0.6, within=(0, 1))
    retire = cycle(
        rate=hazard * unit * (1 - protection * support / (half + support)),
        per_cycle=[spend(1, unit)], publish_extent=True,
    )


coq4 = cell.stock(matrix, "active_coq4", U)
late = cell.stock(matrix, "late_coq_capacity", U)
benzoate = cell.stock(matrix, "hydroxy_methoxy_decaprenylbenzoate", U)
phenol = cell.stock(matrix, "methoxy_decaprenylphenol", U)
dihydroxy = cell.stock(matrix, "methoxy_decaprenylbenzene_1_4_diol", U)
conversion = COQ4Decarboxylation(active=coq4, benzoate=benzoate, phenol=phenol, gas=co2)
completion = QuinoneCompletion(active=late, diol=dihydroxy, q=ubiquinone)
# The late capacity now loses units through ChaperonedRetirement, which owns
# that loss in place of the flat helper, so PYURF supply reaches it.
retirement = ChaperonedRetirement(unit=late, support=chaperone.helper)
# Newly supplied COQ4 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_coq4
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as coq4_location
from runs.nuclear_inventory import cell as coq4_inventory
from runs.contributions.l09_turnover import Access as coq4_access
coq4_unloaded = coq4_inventory.stock(coq4_location, "coq4_unloaded", U)
coq4_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    conversion, completion, retirement,
    synthesis(coq4_unloaded, 0.1 * U / T, source="Assume production and assembly balance retirement."),
    degradation(coq4_unloaded, coq4_retirement, source="Assume a mean active lifetime of 10 T."),
    synthesis(late, 0.1 * U / T, source="Assume production and assembly balance retirement."),
)
# Count only intermediates made from this new precursor pulse.
start: dict[Stock, Quantity] = {
    coq4: 1 * U, late: 1 * U, benzoate: 1 * U, phenol: 0 * U, dihydroxy: 0 * U,
}
start[coq4_unloaded] = 0 * U
parts = (*parts,
    coq4_access(pool=coq4_unloaded).named("bl_coq4_unloaded_access"),
    coq4_access(pool=coq4).named("bl_coq4_competent_access"),
)
