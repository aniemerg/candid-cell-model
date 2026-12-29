"""OPM-P00558-Q15118. PMID 26942675 reports direct
PDHK1 Thr338 phosphorylation by mitochondria-translocated
PGK1 in a human tumor cell context. Choose a conditional
post-import cohort and leave the cytosolic l10_gapdh enzyme
separate. No constitutive matrix PGK1 inferred. Q15118 is
the pyruvate dehydrogenase kinase, distinct from PDPK1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pdk1 import active, pdc, phosphorylated, atp_m, adp_m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrixKinaseCascade(Component):
    source = (
        "Select the short interval before dephosphorylation and "
        "assume accessibility on PDC. Use the existing PDHK1 "
        "dilute slope for PGK1 and assume doubled site 1 "
        "transfer after Thr338 modification for sensitivity. "
        "No fitted activation factor. Buffer Mg and protons."
    )
    pgk: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    inhibition = parameter(0.2 / (U * U * T), nonnegative=True)
    activate = cycle(rate=transfer * pgk * basal * atp,
                     per_cycle=[move(1, basal, modified), move(1, atp, adp)], publish_extent=True)
    inhibit = cycle(rate=inhibition * modified * active * atp,
                    per_cycle=[move(1, active, inactive), move(1, atp, adp)], publish_extent=True)


pgk = cell.stock(matrix, "imported_pgk1", U)
modified = cell.stock(matrix, "pdc_bound_pdk1_pt338", U)
parts: tuple[Component, ...] = (
    MatrixKinaseCascade(pgk=pgk, basal=active, modified=modified, active=pdc,
                         inactive=phosphorylated, atp=atp_m, adp=adp_m),
    Access(pool=active).named("matrix_pdk1_access"),
    degradation(modified, 0.05 / T, source="Retain the basal PDHK1 loss rate."),
    degradation(pgk, 0.05 / T, source="Borrow PDHK1 loss for a finite matrix cohort."),
)
# At matched PDHK1 vary matrix PGK1 and compare acetyl-CoA supply.
# Each phosphorylation uses one ATP. Basal plus modified PDHK1
# changes only with external supply and retirement.
start: dict[Stock, Quantity] = {pgk: 0 * U, modified: 0 * U}
