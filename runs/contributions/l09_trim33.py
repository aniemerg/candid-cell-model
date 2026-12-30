"""Q9UPN9, PMID 19135894. SMAD4 monoubiquitination interferes
with phosphorylated SMAD2 association. Model the TRIM33/USP9X
cycle on the accessible nuclear pair from l07_rbpms, outside the
promoter-bound fraction. Preserve both SMAD2 phosphates.
R-HSA-870477: the modified SMAD4 stays nuclear until l09_smad4_exit
carries it out. Export of the separated SMAD2 stays lumped here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_rbpms import imported
from runs.contributions.l07_smad import smad4
from runs.contributions.l08_usp9x import ReleaseReceptor, usp9x
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2d1 import charged, site
from runs.contributions.l10_tgfbr1 import dual
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SmadExchange(Component):
    source = (
        "Assume nuclear UBE2D1 compatibility and rapid export of the "
        "separated SMAD2. Modified SMAD4 is formed in the nucleus and "
        "leaves by l09_smad4_exit. Apply cytosolic USP9X after return. "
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
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    separate = cycle(rate=transfer * ligase * donor * pair,
                     per_cycle=[move(1, donor, discharged), spend(1, pair),
                                form(1, phospho), form(1, modified)])


class SmadRecovery(ReleaseReceptor):
    source = (
        "PMID 19135894. Split the prior 1 T unit-input assumption into "
        "0.5 T productive capture at unit enzyme and 0.5 T hydrolysis. "
        "Borrow PEX5 timing only. This substrate has a K519 isopeptide "
        "linkage. Count one SMAD4, ubiquitin and USP9X per occupied "
        "enzyme. PEX5 and precursor processing require free USP9X."
    )


occupied = cell.stock(cytosol, "usp9x_monoub_smad4", U)
active = cell.stock(nucleus, "active_trim33", U)
modified = cell.stock(cytosol, "monoub_smad4", U)
exiting = cell.stock(nucleus, "nuclear_monoub_smad4", U)
parts: tuple[Component, ...] = (
    SmadExchange(ligase=active, donor=charged, discharged=site, pair=imported,
                 phospho=dual, modified=exiting),
    SmadRecovery(enzyme=usp9x, client=modified, bound=occupied, receptor=smad4, ub=ubiquitin),
    # Free nuclear TRIM33 is drawn by its own loss, by this transfer and
    # by the SMAD3:SMAD4 trimer contact in l04b_trim33_trimer, so its one
    # policy is published here with the declaration.
    Access(pool=active).named("nuclear_trim33_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady nuclear delivery at 0.5 U."),
    degradation(active, 0.1 / T, source="Borrow 10 T free UBE2D1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, modified: 0 * U, occupied: 0 * U, exiting: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_trim33 = measured_lifetime("TRIM33", active)
parts = life_trim33.renew(parts)
start.update(life_trim33.start)
