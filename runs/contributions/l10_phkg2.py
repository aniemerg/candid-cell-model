"""In the liver cohort start with some PYGL-a reassigned to b.
More PHKG2 sites during a calcium pulse deliver additional PYGL-a
to the UDP-glucose-sensitive route. Use one b subunit and one ATP
per transfer (P15735, two of each per dimer). Retain a+b before
active turnover. Do not supply a second source of PYGL-a.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pygl import active as pygl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LiverPhosphorylaseActivation(Component):
    source = (
        "P15735 PMID 35549678. Count PHKG2 sites in assembled hepatic "
        "PHKA2-PHKB-PHKG2-calmodulin units. Rat liver kinase at 0.1 "
        "micromolar calcium shows increased Vm and lower apparent b Km "
        "(PMID 7132965). Approximate net calcium-dependent increment by "
        "a single gate, assumed midpoint at that concentration with "
        "1 micromolar/U as in PLCD1. Ignore calcium depletion. Borrow "
        "l10_phkg1 ATP midpoint and unit hazard at saturating cofactors."
    )
    kinase: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    midpoint = parameter(0.1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(
        rate=activity * kinase * resting * ca / (ca + midpoint) * atp / (atp + 2 * U),
        per_cycle=[move(1, resting, activated), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "liver_phkg2_holoenzyme_sites", U)
resting = cell.stock(cytosol, "liver_pygl_b", U)
route = LiverPhosphorylaseActivation(kinase=active, ca=calcium, resting=resting, activated=pygl,
                                     atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional preassembled liver cohort."),
    degradation(active, 0.1 / T, source="Assume mean active lifetime 10 T like PHKG1."),
)
start: dict[Stock, Quantity] = {active: 0 * U, resting: 0 * U}
