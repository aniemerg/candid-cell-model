"""Q9UPQ7. doi:10.1038/ncomms5832 links DVL3 ubiquitylation to
FZD4 uptake in cell and vascular models. Supply a separate eligible
surface FZD4 cohort outside WNT3A-LRP6. Use l02_nxn allocation
for DVL3. Each bound or internal unit holds one DVL3 and one FZD4.
No inference of receptor proteolysis or permanent signal termination.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l06_dvl3 import dvl3
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FrizzledSorting(Component):
    source = (
        "Borrow DVL3-G3BP2 association and release times. Assume "
        "one E2 package modifies receptor-bound DVL3 followed by "
        "rapid uptake at unit-input 1/T commitment as for RNF43."
    )
    receptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=association * receptor * scaffold,
                 per_cycle=[spend(1, scaffold), move(1, receptor, pair)])
    release = cycle(rate=off * pair, per_cycle=[form(1, scaffold), move(1, pair, receptor)])
    sort = cycle(rate=transfer * enzyme * package * pair,
                 per_cycle=[spend(1, package), move(1, pair, internal)], publish_extent=True)


active, surface, bound, internal = (
    cell.stock(cytosol, name, U) for name in
    ("active_pdzrn3", "pcp_surface_fzd4", "fzd4_dvl3", "internal_fzd4_ub_dvl3")
)
parts: tuple[Component, ...] = (
    FrizzledSorting(receptor=surface, scaffold=dvl3, pair=bound, enzyme=active,
                    package=donor, internal=internal),
    Access(pool=bound).named("fzd4_dvl3_access"),
    synthesis(active, 0 * U / T, source="Conditional endothelial PDZRN3 pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T cytosolic ligase lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, surface, bound, internal)}

parts = (*parts, *shared_draws(active))
