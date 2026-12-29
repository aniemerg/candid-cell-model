"""Q02094 rows 362993 and 363026, IDA, PMID 15856280 (HeLa with RhAG).
PMID 15572441 reports rapid alkalinization with inward gradients in red
cells. Model only neutral CH3NH2 passage, without assigning an obligatory
counter-ion or excluding charged transport. Count accessible neutral base.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l08_zinc import acid, lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Methylamine(Component):
    source = (
        "Biochem J 210:929 (1983), rat hepatocytes. Borrow separation between "
        "facilitated entry and acidic accumulation. Assume equal effective "
        "volumes, symmetric dilute transfer, and fast lysosome access. Trap "
        "one proton per CH3NH3+, unavailable to zinc exchange until release."
    )
    channel: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    # At unit channel and 2 U acid assume entry and sequestration on 1 T
    # scales with slower escape for preferential lysosomal trapping.
    permeability = parameter(1 / (U * T), nonnegative=True)
    trapping = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.1 / T, nonnegative=True)
    entry = flow(source=bath, target=free, rate=permeability * channel * bath)
    exit_cell = flow(source=free, target=bath, rate=permeability * channel * free)
    protonate = cycle(rate=trapping * free * protons,
                      per_cycle=[spend(1, free), spend(1, protons), form(1, bound)])
    release = cycle(rate=escape * bound,
                    per_cycle=[spend(1, bound), form(1, free), form(1, protons)])


rhag = cell.stock(cytosol, "surface_rhag", U)
bath = cell.stock(cytosol, "methylamine_outside", U)
free = cell.stock(cytosol, "neutral_methylamine", U)
bound = cell.stock(lysosome, "trapped_methylammonium", U)
route = Methylamine(channel=rhag, bath=bath, free=free, protons=acid, bound=bound)
supply = synthesis(rhag, 0.1 * U / T, source="Assume 1 U active steady surface capacity.")
loss = degradation(rhag, 0.1 / T, source="Assumed 10 T mean lifetime as in TauT.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route, supply, loss,
    SharedDraw(pool=free).named("cytosol_neutral_methylamine_shared_draw"))
# Pulse bath explicitly. Include bound in both amine and proton balances.
start: dict[Stock, Quantity] = {rhag: 1 * U, bath: 0 * U, free: 0 * U, bound: 0 * U}
