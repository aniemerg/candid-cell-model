"""R-HSA-9932859 and PMID 23452855, mouse and cellular evidence
for weak SCF-FBXL21 activity antagonizing nuclear FBXL3. Borrow the
ordering for the existing human CRY1 pulse only. Do not assign a
cytosolic flux to this nuclear cohort or infer a circadian period.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_fbxl3 import primed, tagged
from runs.contributions.l09_kdm2a import ScfAssembly, core
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class WeakTagging(Component):
    source = (
        "Match FBXL3 binding and release. Assume fourfold slower "
        "transfer, making escape more likely than tagging at unit "
        "donor. Return the complete ligase after either outcome."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, client)])
    tag = cycle(rate=transfer * bound * package,
                per_cycle=[spend(1, bound), spend(1, package), form(1, ligase), form(1, tagged)])


receptor = cell.stock(nucleus, "free_fbxl21", U)
active = cell.stock(nucleus, "active_scf_fbxl21", U)
bound = cell.stock(nucleus, "scf_fbxl21_phospho_cry1", U)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_fbxl21"),
    WeakTagging(ligase=active, client=primed, bound=bound, package=nuclear_donor, tagged=tagged),
    Access(pool=primed).named("primed_cry1_access"),
    Access(pool=active).named("fbxl21_access"),
    Access(pool=bound).named("fbxl21_cry1_access"),
    synthesis(receptor, 0.05 * U / T, source="Assume equal nuclear supply to FBXL3."),
    degradation(active, 0.1 / T, source="Match client-free FBXL3 lifetime."),
)
start: dict[Stock, Quantity] = {receptor: 0.5 * U, active: 0 * U, bound: 0 * U}
