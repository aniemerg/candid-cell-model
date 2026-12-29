"""MAR13087 A6NK06 RHEA:15254. Count only free cis-aconitate.
Human SUGCT Q9HAC7 accepts itaconate (PMID 34492704). Keep the
two activities independently conditional. No assumption of routine
coexpression of a macrophage ACOD1 cohort with SUGCT. A separate
matrix itaconate input can feed the latter alone.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_cis_aconitate import cis
from runs.contributions.l03_citramalyl import incoming
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ItaconateTurnover(Component):
    source = (
        "Assume the ACO2 hydration timescale at unit ACOD1, buffered H+. "
        "Borrow unit dilute CoA transfer in both directions as a neutral "
        "equilibrium proxy. Track only the ester accessible to AUH."
    )
    decarboxylase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=k * decarboxylase * cis,
                    per_cycle=[move(1, cis, acid), form(1, gas)], publish_extent=True)
    activate = cycle(rate=transfer * enzyme * donor * acid,
                     per_cycle=[move(1, donor, spent), move(1, acid, ester)], publish_extent=True)
    reverse = cycle(rate=transfer * enzyme * spent * ester,
                    per_cycle=[move(1, spent, donor), move(1, ester, acid)], publish_extent=True)


acod1 = cell.stock(matrix, "active_acod1", U)
sugct = cell.stock(matrix, "active_sugct", U)
acid = cell.stock(matrix, "itaconate", U)
parts: tuple[Component, ...] = (
    ItaconateTurnover(decarboxylase=acod1, enzyme=sugct, cis=cis, acid=acid, gas=co2,
                      donor=succinyl, spent=succinate, ester=incoming),
    Access(pool=incoming).named("matrix_itaconyl_access"),
    *(part for enzyme in (acod1, sugct) for part in (
        synthesis(enzyme, 0 * U / T, source="Independent optional mature cohorts."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T mean lifetime as for matrix HIBCH."),
    )),
)
# Net C5 transfer releases succinate for complex II. CLYBL can then
# return the single CoA moiety on acetyl-CoA alongside C3 pyruvate.
start: dict[Stock, Quantity] = {acod1: 0 * U, sugct: 0 * U, acid: 0 * U}
