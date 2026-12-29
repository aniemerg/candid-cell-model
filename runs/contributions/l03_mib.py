"""R-HSA-8949609 PMID 25781180. Select the MIC60, MIC19 and
SAMM50 core supported in human MIB. Include a competent MIC10
module in each MICOS scaffold set. Peripheral composition and
absolute subunit counts are unresolved. Count contact-associated
curvature sites as a proxy, without assigning angles or ATP yield.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_samm50 import active
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class CristaContact(Component):
    source = (
        "One MIC19 bridge unit per MIC60 scaffold site and one SAM "
        "site per contact. Test the limiting case of mutually exclusive "
        "TOMM40 insertion and bridge occupancy. Borrow SAM unit binding "
        "time and assume 4 T residence. Closed scaffold cohort."
    )
    core: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    micos: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    curved: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    build = cycle(rate=k * core * bridge,
                  per_cycle=[move(1, core, micos), spend(1, bridge)], publish_extent=True)
    connect = cycle(rate=k * sam * micos,
                    per_cycle=[move(1, micos, curved), spend(1, sam)], publish_extent=True)
    detach = cycle(rate=off * curved,
                   per_cycle=[move(1, curved, micos), form(1, sam)], publish_extent=True)


# Inner membrane under matrix, intermembrane bridge under outer
# membrane convention of SAMM50. No soluble transport represented.
core = cell.stock(matrix, "mic60_mic10_scaffold_sets", U)
bridge = cell.stock(matrix, "mic19_bridge_units", U)
micos = cell.stock(matrix, "mic19_micos", U)
curved = cell.stock(cytosol, "mib_crista_contacts", U)
parts: tuple[Component, ...] = (
    CristaContact(core=core, bridge=bridge, micos=micos, sam=active, curved=curved),
)
# Vary MIC19 at fixed TOMM40. One SAM site per curved contact,
# returned to the common pool upon dissociation.
start: dict[Stock, Quantity] = {core: 0 * U, bridge: 0 * U, micos: 0 * U, curved: 0 * U}
