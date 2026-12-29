"""Return glutathionylated beta-actin to the shared monomer pool.

Compare filament formation with a matched modified ACTB pulse and
vary GSTO1. Each modified molecule retains one glutathione equivalent.
Sum free GSH, twice GSSG and protein-bound glutathione across the
exchange. Include modified actin in the original monomer balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ActinThiolExchange(Component):
    source = (
        "P78417 PMID 23888047 GSTO1-1 deglutathionylation of beta-actin "
        "in T47-D cells. Assume one mixed disulfide blocks polymerization "
        "and rapid enzyme regeneration by GSH. Borrow GSTO2 half-scales "
        "1 U and maximum 2/T per active site. Optional direct GSSG "
        "exchange in an oxidizing pulse only, off by default. Buffered H+."
    )
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    exchange = parameter(0 / (U * T), nonnegative=True)
    activity = parameter(2 / T, nonnegative=True)
    protect = cycle(rate=exchange * available * oxidized,
                    per_cycle=[move(1, available, modified), move(1, oxidized, reduced)])
    restore = cycle(rate=activity * enzyme * modified / (1 * U + modified) * reduced / (1 * U + reduced),
                    per_cycle=[move(1, modified, available), spend(1, reduced), form(1, oxidized)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_gsto1_sites", U)
modified = cell.stock(cytosol, "glutathionylated_actb", U)
parts: tuple[Component, ...] = (
    ActinThiolExchange(enzyme=active, available=actb_protein, modified=modified, reduced=gsh, oxidized=gssg),
    synthesis(active, 0.1 * U / T, source="Assume delivery maintaining 1 U sites."),
    degradation(active, 0.1 / T, source="Assume 10 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, modified: 0 * U}
