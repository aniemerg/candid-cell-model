"""A2VDF0 RHEA:25580. Reversible cytosolic L-fucose mutarotation.

Reactome R-HSA-6787677 gives 29.5% alpha, 70.5% beta and beta entry
to salvage. Interpret the FUCA1 export as already beta-accessible.
PMID 3607036 reports beta preference for L-fucose dehydrogenase.
Approximate this as beta-only oxidation for HSD17B14. Place its former
unit sugar input in the alpha pool instead of initializing the same
free sugar twice. Count both forms plus lactone, fucose 1-P and
GDP-fucose through salvage until further transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_fuca1 import cyt as beta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FucoseMutarotation(Component):
    source = (
        "Assume spontaneous relaxation at 0.05/T and another 1/T "
        "at unit active dimer, on the FCSK timescale. Impose the "
        "same isolated anomer ratio on both contributions."
    )
    enzyme: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    basal = parameter(0.05 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    _rate = basal + activity * enzyme
    forward = flow(source=alpha, target=beta, rate=0.705 * _rate * alpha, publish_total=True)
    reverse = flow(source=beta, target=alpha, rate=0.295 * _rate * beta, publish_total=True)


active = cell.stock(cytosol, "active_fuom_dimer", U)
alpha = cell.stock(cytosol, "alpha_l_fucose", U)
parts: tuple[Component, ...] = (
    FucoseMutarotation(enzyme=active, alpha=alpha, beta=beta),
    Access(pool=beta).named("beta_l_fucose_access"),
    synthesis(active, 0.1 * U / T, source="Assume unit active dimer supply at steady state."),
    degradation(active, 0.1 / T, source="Borrow HSD17B14 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, alpha: 1 * U}
