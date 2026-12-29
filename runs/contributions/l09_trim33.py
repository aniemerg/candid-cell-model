"""Q9UPN9, PMID 19135894. SMAD4 monoubiquitination interferes
with phosphorylated SMAD2 association. Model the TRIM33/USP9X
cycle on the accessible nuclear pair from l07_rbpms, outside the
promoter-bound fraction. Preserve both SMAD2 phosphates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_rbpms import imported
from runs.contributions.l07_smad import smad4
from runs.contributions.l08_pex5 import usp9x
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_ube2d1 import charged, site
from runs.contributions.l10_tgfbr1 import dual
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SmadExchange(Component):
    source = (
        "Assume nuclear UBE2D1 compatibility and rapid export of both "
        "separated products. Apply cytosolic USP9X after return. "
        "Borrow 1 T transfer at unit ligase and donor and 1 T cleavage "
        "at unit hydrolase. Only unmodified SMAD4 re-enters the shared "
        "SMAD1 and SMAD2 competition."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    separate = cycle(rate=transfer * ligase * donor * pair,
                     per_cycle=[move(1, donor, discharged), spend(1, pair),
                                form(1, phospho), form(1, modified)])
    restore = cycle(rate=cleavage * hydrolase * modified,
                    per_cycle=[spend(1, modified), form(1, available), form(1, ub)])


active = cell.stock(nucleus, "active_trim33", U)
modified = cell.stock(cytosol, "monoub_smad4", U)
parts: tuple[Component, ...] = (
    SmadExchange(ligase=active, donor=charged, discharged=site, pair=imported,
                 phospho=dual, modified=modified, hydrolase=usp9x, available=smad4, ub=ubiquitin),
    synthesis(active, 0.05 * U / T, source="Assume steady nuclear delivery at 0.5 U."),
    degradation(active, 0.1 / T, source="Borrow 10 T free UBE2D1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, modified: 0 * U}
