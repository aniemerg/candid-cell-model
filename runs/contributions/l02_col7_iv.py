"""R-HSA-4084501. PMID 16563355 biosensor experiments support
high-affinity type VII NC1 binding to both laminin-332 and type IV.
Use the same single accessible NC1 contact on the mature VII dimer
and one patch on an assembled alpha112 IV node. One bridge therefore
accounts for six COL7A1, sixteen COL4A1 and eight COL4A2 chains.

Borrow the 1/(U T) capture and 0.1/T release from laminin-332 to
compare availability at equal effective affinity. Assume occupied
nodes do not recruit integrins during this window. Use existing
node and dimer allocations. More IV can divert VII from laminin-332.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col7a1 import mature
from runs.contributions.l02_network_iv import node
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasementAnchor(Component):
    source = __doc__
    dimer: Stock = reads_amount(U)
    network: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=capture * dimer * network,
                 per_cycle=[move(1, network, bridge), spend(1, dimer)], publish_extent=True)
    detach = cycle(rate=off * bridge, per_cycle=[move(1, bridge, network), form(1, dimer)])


bridge = cell.stock(cytosol, "matrix_collagen_vii_iv112_bridge", U)
route = BasementAnchor(dimer=mature, network=node, bridge=bridge)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bridge: 0 * U}
