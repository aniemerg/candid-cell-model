"""R-HSA-2328145. Recombinant nidogen bridges laminin and IV
(PMID 1717261, Kd <= 1 nM for separate binding assays). Start from
existing CPX-1265, counting nidogen only once. Allow integrin contact
before or after network attachment. Assume accessible independent sites
and loss of the collagen contact before laminin-nidogen dissociation.

Borrow 1/(U T) capture and 0.1/T release for network retention.
These imply 1 nM at an assumed local scale of 10 nM/U. Preserve
l12_laminin111 receptor rates. At fixed alpha112 node supply, retained
111 competes with collagen VII. Count one node per connected complex
and one talin and receptor in each adherent state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_network_iv import node
from runs.contributions.l12_laminin111 import site, adhesion
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NidogenNetwork(Component):
    source = __doc__
    matrix: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    adhesion: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    connected: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(connected, capacity=limit * connected, grant=proportional)
    contacts = share(adhesion, capacity=limit * adhesion, grant=proportional)
    anchors = share(anchored, capacity=limit * anchored, grant=proportional)
    join = cycle(rate=encounter * retained * matrix,
                 per_cycle=[move(1, retained, connected), spend(1, matrix)], publish_extent=True)
    leave = cycle(rate=release * connected, per_cycle=[move(1, connected, retained), form(1, matrix)])
    anchor = cycle(rate=encounter * adhesion * matrix,
                   per_cycle=[move(1, adhesion, anchored), spend(1, matrix)], publish_extent=True)
    detach = cycle(rate=release * anchored, per_cycle=[move(1, anchored, adhesion), form(1, matrix)])
    bind = cycle(rate=encounter * connected * receptor,
                 per_cycle=[move(1, connected, anchored), spend(1, receptor)], publish_extent=True)
    unbind = cycle(rate=escape * anchored, per_cycle=[move(1, anchored, connected), form(1, receptor)])


connected = cell.stock(cytosol, "matrix_cpx1265_iv112_node", U)
anchored = cell.stock(cytosol, "matrix_cpx1265_iv112_beta1_talin", U)
route = NidogenNetwork(matrix=node, retained=site, adhesion=adhesion, receptor=attached,
                       connected=connected, anchored=anchored)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {connected: 0 * U, anchored: 0 * U}
