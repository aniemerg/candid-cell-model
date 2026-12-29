"""Compare vesicular acetylcholine at matched V-ATPase and VAChT.

Use a cholinergic VGLUT3 pulse without VGLUT1/2. Include glutamate
in cytosol and vesicle. Each additional ten returned protons cost three
ATP. Track both basal and added recovery extents. Exclude the distinct
plasma membrane phosphate mode before exocytosis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_vglut1 import vesicle, glutamate, loaded, acid, displaced, pump
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CholinergicLoading(Component):
    source = (
        "Q8NDX2 RHEA:66336 PMID 12151341 glutamate uniport. PMID "
        "18278042 mouse striatal colocalization and increased vesicular "
        "ACh uptake. Hypothesize inward anion passage relieves electrical "
        "opposition to the existing pump. Limit the added recovery "
        "hazard to its basal value, with half relief at unit loading "
        "flux. Use 1/T unit-input loading with permissive voltage and "
        "chloride. Share displaced protons above two pools/T. Borrow "
        "VesicleRecovery coupling and buffer water."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atpase: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(displaced, capacity=limit * displaced, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(0.1 / (U * U * T), nonnegative=True)
    _input = activity * carrier * cyt
    load = flow(source=cyt, target=lumen, rate=_input, publish_total=True)
    assist = cycle(
        rate=recovery * atpase * atp * displaced * _input / (1 * U / T + _input),
        per_cycle=[move(10, displaced, acid), move(3, atp, adp), form(3, pi)], publish_extent=True,
    )


active = cell.stock(vesicle, "active_vglut3", U)
route = CholinergicLoading(carrier=active, cyt=glutamate, lumen=loaded, atpase=pump, displaced=displaced,
                           acid=acid, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional colocalized transporter pulse.")
loss = degradation(active, 0.1 / T, source="Borrow VGLUT1 10 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
