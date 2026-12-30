"""In a LIN28-low somatic cohort, reassign some starting pre-let-7
to an immature group II pool. More TUT7 restores DICER1 access.
Count one hairpin throughout, one UMP added per maturation and one
PPi released. Existing ready precursor arrivals remain independent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_dicer import precursor
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_tpk1 import utp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GroupTwoMaturation(Component):
    source = (
        "Q5VYS8 RHEA:14785. PMID 23063654 supports group II "
        "pre-let-7 mono-uridylation for Dicer access. Select TUT7 "
        "among redundant transferases. Keep LIN28A-TUT4 diversion "
        "distinct. Assume buffered metal and a 1 T wait at unit "
        "enzyme and UTP, matching DICER1 capture."
    )
    enzyme: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mature = cycle(rate=activity * enzyme * immature * donor,
                   per_cycle=[move(1, immature, ready), spend(1, donor), form(1, released)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_tut7", U)
immature = cell.stock(cytosol, "group_ii_pre_let7_pending", U)
route = GroupTwoMaturation(enzyme=active, immature=immature, ready=precursor, donor=utp, released=ppi)
# Newly supplied TUT7 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_tut7
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as tut7_location
from runs.nuclear_inventory import cell as tut7_inventory
from runs.contributions.l09_turnover import Access as tut7_access
tut7_unloaded = tut7_inventory.stock(tut7_location, "tut7_unloaded", U)
tut7_retirement = 0.1 / T

# TUT7 (UniProt Q5VYS8, RHEA:14785) supplies the cytosol pool read by GroupTwoMaturation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "TUT7", tut7_unloaded, 0.1 * U / T,
    source='Assume balanced supply at 1 U.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(tut7_unloaded, tut7_retirement, source="Borrow DICER1 mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, immature: 0 * U}
start.update(expression_birth.start)
start[tut7_unloaded] = 0 * U
parts = (*parts,
    tut7_access(pool=tut7_unloaded).named("bl_tut7_unloaded_access"),
    tut7_access(pool=active).named("bl_tut7_competent_access"),
)
