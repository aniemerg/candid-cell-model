"""Reactome R-HSA-9011346, Kuwako et al. PMID 20696379, mouse
precerebellar neurons extrapolated to the optional human cohort.
Replace l06_robo31 instantaneous MSI1 response by one binding site.
At equal ROBO3.1 input vary MSI1 and follow shared ribosome draw.
Each complex counts once toward both closed partner totals. Treat
initiation as sampling a template without displacing its regulator.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions import l06_robo31 as robo, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MusashiOccupancy(Component):
    source = (
        "Assume 1 T residence and preserve the prior half response at "
        "1 U free MSI1 at equilibrium. Retain basal and saturated rates."
    )
    initiation: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on_rate * factor * message,
                 per_cycle=[spend(1, factor), spend(1, message), form(1, bound)])
    release = cycle(rate=off_rate * bound,
                    per_cycle=[spend(1, bound), form(1, factor), form(1, message)])
    load = control(target=initiation, replace=free * (
        robo.route.baseline * (message + bound) + robo.route.gain * bound
    ))


bound = cell.stock(cytosol, "robo3_1_msi1", U)
parts: tuple[Component, ...] = (
    MusashiOccupancy(initiation=robo.route.initiate, message=robo.message,
                     factor=robo.msi1, bound=bound, free=tr.free),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
