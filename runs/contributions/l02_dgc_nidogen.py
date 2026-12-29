"""R-HSA-2328129. Can the two sides of the DGC assemble together?

PMC2121071 supports muscle dystrophin-complex association with actin.
PMIDs 27526028 and 7781764 support separate alpha2 and gamma1
interactions on laminin-211. Permit intracellular dystrophin capture
before or after extracellular nidogen. Assume simultaneous occupancy,
without assigning direct dystrophin-nidogen contact or mechanical load.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l02_sarcolemma import bridged
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l12_dystrophin import ActinAnchor, linker, anchored
from runs.contributions.l12_laminin111 import nidogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DystrophinExchange(Component):
    source = (
        "Preserve the 10 T residence of each interaction regardless "
        "of order, including excess actin track approximation. Permit "
        "two unit demands before sharing on newly exchangeable states."
    )
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


complete = cell.stock(cytosol, "actin_anchored_dgc_laminin211_nidogen", U)
parts: tuple[Component, ...] = (
    DystrophinExchange(available=linker).named("dystrophin_access"),
    DystrophinExchange(available=anchored).named("anchored_dgc_access"),
    DystrophinExchange(available=complete).named("nidogen_dgc_access"),
    ActinAnchor(surface=bridged, linker=linker, tracks=filament,
                anchored=complete).named("dystrophin_after_nidogen"),
    MatrixContact(receptor=anchored, matrix=nidogen, bound=complete,
                  release=0.1 / T).named("nidogen_after_dystrophin"),
)
# At fixed laminin-211 and DAG1 supply vary cortical tracks. Compare
# free nidogen for laminin-111 and free dystrophin. Complete counts
# one dystrophin, one DAG1 pair, one laminin trimer and one nidogen.
start: dict[Stock, Quantity] = {complete: 0 * U}
