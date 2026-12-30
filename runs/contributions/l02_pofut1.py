"""A folded EGF repeat uses shared ER GDP-fucose before Golgi MFNG.

Q9H488 RHEA:63644. Track one site per COPII cargo, selected to accept
both POFUT1 and subsequent Fringe extension. PMID 11524432 uses the
F7 EGF domain. Borrow its half-points for this tracer without inferring
that F7 itself follows the downstream Fringe route. ER and Golgi states
remain distinct during transport. Proton availability buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_mfng import acceptor
from runs.contributions.l06_pofut4 import gdp, lumen
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EGFFucosylation(Component):
    source = (
        "Q9H488 PMID 11524432 apparent Km 6 micromolar F7 domain and "
        "4 micromolar GDP-fucose. Assume 10 micromolar per U of each "
        "ER reactant, separable saturation, 1/T maximum turnover on "
        "the POFUT4 illustrative time scale. No ordered binding inferred."
    )
    active: Stock = reads_amount(U)
    repeat: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    site_half = parameter(0.6 * U, within=(0.001, 1000))
    donor_half = parameter(0.4 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=turnover * active * repeat / (site_half + repeat) * donor / (donor_half + donor),
        per_cycle=[move(1, repeat, modified), move(1, donor, released)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_pofut1", U)
repeat = cell.stock(cytosol, "er_pofut1_folded_egf", U)
modified = cell.stock(cytosol, "er_egf_o_fucose", U)
loaded = cell.stock(cytosol, "copii_egf_o_fucose", U)
outbound = cell.stock(cytosol, "outbound_egf_o_fucose", U)
route = EGFFucosylation(active=active, repeat=repeat, donor=lumen, modified=modified, released=gdp)
export = Budding(cargo=modified, capacity=free, loaded=loaded,
                 outbound=outbound, arrived=acceptor).named("pofut1_export")
parts: tuple[Component, ...] = (
    route, export,
    synthesis(active, 0.05 * U / T, source="Assume steady ER maturation at 1 U."),
    degradation(active, 0.05 / T, source="Borrow POFUT4 20 T lifetime."),
)
# Replace Golgi acceptor pulse with ER repeat. Compare MFNG and POFUT2
# extent at fixed GDP-fucose and varied POFUT1. Each site past initial
# transfer accounts for one GDP, and loaded reserves one COPII slot.
start: dict[Stock, Quantity] = {active: 1 * U, repeat: 0 * U, modified: 0 * U, loaded: 0 * U, outbound: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_pofut1 = measured_lifetime("POFUT1", active)
parts = life_pofut1.renew(parts)
start.update(life_pofut1.start)
