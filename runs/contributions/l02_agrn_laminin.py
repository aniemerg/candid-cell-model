"""R-HSA-2396124. PMID 15694127 supports agrin NtA recognition
of laminin gamma1. Select extracellular long N-terminal Z+ agrin
and muscle laminin-211. Retain access to LRP4:MuSK through the
distinct C terminus (PMID 37252960). Both orders of assembly allowed.
Restrict this subset to free laminin before other matrix contacts.

Assume independent contacts, borrowing both 1/(U T) and 0.1/T scales
from l02_agrn_lrp4 and l02_sarcolemma, 2/T shared access. Count each
bridge in agrin, laminin and receptor totals. Tethering draws agrin
from DAG1 competition while preserving receptor recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_agrn_dag1 import plus
from runs.contributions.l02_agrn_lrp4 import pair, bound
from runs.contributions.l05_laminin211 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AgrinMatrixBridge(Component):
    source = __doc__
    agrin: Stock = reads_amount(U)
    laminin: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    pairs = share(receptor, capacity=limit * receptor, grant=proportional)
    complexes = share(ternary, capacity=limit * ternary, grant=proportional)
    anchors = share(anchored, capacity=limit * anchored, grant=proportional)
    bridges = share(bridge, capacity=limit * bridge, grant=proportional)
    tether = cycle(rate=capture * agrin * laminin,
                   per_cycle=[move(1, agrin, anchored), spend(1, laminin)], publish_extent=True)
    detach = cycle(rate=off * anchored, per_cycle=[move(1, anchored, agrin), form(1, laminin)])
    dock = cycle(rate=capture * anchored * receptor,
                 per_cycle=[move(1, anchored, bridge), spend(1, receptor)], publish_extent=True)
    undock = cycle(rate=off * bridge, per_cycle=[move(1, bridge, anchored), form(1, receptor)])
    retain = cycle(rate=capture * ternary * laminin,
                   per_cycle=[move(1, ternary, bridge), spend(1, laminin)], publish_extent=True)
    release = cycle(rate=off * bridge, per_cycle=[move(1, bridge, ternary), form(1, laminin)])


anchored = cell.stock(cytosol, "laminin211_agrn_zplus", U)
bridge = cell.stock(cytosol, "laminin211_agrn_zplus_lrp4_musk", U)
route = AgrinMatrixBridge(agrin=plus, laminin=outside, receptor=pair, ternary=bound,
                          anchored=anchored, bridge=bridge)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {anchored: 0 * U, bridge: 0 * U}
