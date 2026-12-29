"""Compare CHKB output and CTL1 proton transport with FLVCR2 omitted.

Each substrate moves between two pre-existing pools. Net uptake equals
inward minus outward flux before the other carriers and CHKB are counted.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_slc44a1 import etn
from runs.contributions.l06_chkb import choline, ethanolamine
from runs.contributions.l08_cht1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HeadgroupDiffusion(Component):
    source = (
        "Q9UPI3 RHEA:32751. PMID 38778100 human FLVCR2 uptake Km "
        "64 micromolar choline, 41.5 micromolar ethanolamine. Assume "
        "100 micromolar/U on both faces, symmetric competitive transport "
        "without proton coupling, negligible electrical bias, 1/T limiting "
        "turnover and two unit ethanolamine demands per side. SLC44A2 "
        "and SLC25A48 allocate external and internal choline."
    )
    carrier: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    eo: Stock = reads_amount(U)
    ei: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    external = share(eo, capacity=limit * eo, grant=proportional)
    internal = share(ei, capacity=limit * ei, grant=proportional)
    _rate = turnover * carrier / (1 + (co + ci) / (0.64 * U) + (eo + ei) / (0.415 * U))
    choline_in = flow(source=co, target=ci, rate=_rate * co / (0.64 * U), publish_total=True)
    choline_out = flow(source=ci, target=co, rate=_rate * ci / (0.64 * U), publish_total=True)
    etn_in = flow(source=eo, target=ei, rate=_rate * eo / (0.415 * U), publish_total=True)
    etn_out = flow(source=ei, target=eo, rate=_rate * ei / (0.415 * U), publish_total=True)


carrier = cell.stock(cytosol, "surface_flvcr2", U)
route = HeadgroupDiffusion(carrier=carrier, co=outside, ci=choline, eo=etn, ei=ethanolamine)
supply = synthesis(carrier, 0 * U / T, source="Optional FLVCR2 surface pulse.")
loss = degradation(carrier, 0.05 / T, source="Illustrative 20 T mean surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
