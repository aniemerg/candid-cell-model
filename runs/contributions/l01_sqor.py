"""An optional matrix sulfur cohort connects glutathione to respiratory Q.

Add one GSH equivalent per GSSH to the l02_glrx2 glutathione balance.
Each captured sulfur reduces one Q, leaving total Q plus QH2 unchanged
by this step. Follow downstream complex III turnover independently.
The same enzyme can instead pass the sulfur to sulfite, in
l03_sqor_sulfite.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_glrx2 import reduced
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SulfurTransfer(Component):
    source = (
        "Q9Y6N5 rows 789515 IDA and 789523 TAS. PMID 25725526, human "
        "enzyme two-electron transfer to CoQ. Select glutathione as the "
        "sulfane acceptor per GO:0106436. Assume matrix access and bound "
        "FAD cycling, buffer protons. Pool binding intermediates with "
        "one turnover/T at unit reactants as for PRODH2. Allow two unit "
        "demands per T for competition with disulfide repair."
    )
    enzyme: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    gssh: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    access = share(gsh, capacity=capacity * gsh, grant=proportional)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * sulfur * gsh * q,
        per_cycle=[spend(1, sulfur), spend(1, gsh), spend(1, q), form(1, gssh), form(1, qh2)],
        publish_extent=True,
    )


active = cell.stock(matrix, "inner_membrane_sqor", U)
sulfide = cell.stock(matrix, "sulfide", U)
gssh = cell.stock(matrix, "glutathione_persulfide", U)
reaction = SulfurTransfer(enzyme=active, sulfur=sulfide, gsh=reduced, gssh=gssh,
                          q=ubiquinone, qh2=ubiquinol)
supply = synthesis(active, 0.05 * U / T, source="Assume net inner membrane delivery balancing 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime for active SQOR.")
parts: tuple[Component, ...] = (
    reaction, supply, loss,
    # This glutathione arm and the sulfite arm of l03_sqor_sulfite both
    # draw on matrix sulfide.
    Access(pool=sulfide).named("matrix_sulfide_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, sulfide: 0 * U, gssh: 0 * U}
