"""R-HSA-72647. Reticulocyte globin work PMID 6853548 and
reconstituted initiation PMC5726853 motivate testing accessory-
assisted helicase activation on the optional H1-0 template.
Assume the joint eIF4B/H allotment supplies one eIF4B opportunity.
The existing direct eIF4F route is the unassisted alternative.
Reserve one allotment only to hydrolysis. A stalled open message
can relax without returning the spent ATP. Compare fixed H1-0 with
and without accessory for eIF3 capture and ATP per H1-0 start.

Count engaged in accessory totals and both intermediates in eIF4F,
message and factor totals. One ATP per opening with no second cost
at loading. The same H1-0 ribosome completion route handles both.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l04_eif4f as route
from runs.contributions.l06_linear import accessory
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssistedOpening(Component):
    source = "Assume 0.5 T activation and loading at unit partners with slower 2 T relaxation."
    engaged: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    activation = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    relaxation = parameter(0.5 / T, nonnegative=True)
    unwind = cycle(rate=activation * engaged * atp,
                   per_cycle=[move(1, engaged, opened), form(1, helper), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    relax = flow(source=opened, target=complete, rate=relaxation * opened)
    start_loading = cycle(rate=loading * opened * free,
                          per_cycle=[move(1, opened, capped), form(1, scaffold), form(1, enzyme),
                                     move(1, free, busy)], publish_extent=True)


engaged = cell.stock(cytosol, "h1_0_eif4f_accessory", U)
opened = cell.stock(cytosol, "h1_0_eif4f_open", U)
parts: tuple[Component, ...] = (
    Access(pool=engaged).named("h10_4b_access"),
    Access(pool=opened).named("h10_open_access"),
    # Same 2/(U T) capture and 0.5/T dissociation as eIF3 accessory recruitment.
    route.cap.CapPartner(cap=route.complete, partner=accessory, occupied=engaged).named("h10_4b_bind"),
    AssistedOpening(engaged=engaged, helper=accessory, opened=opened, complete=route.complete,
                    atp=route.helicase.energy.atp_c, adp=route.helicase.energy.adp_c,
                    pi=route.phosphate_c, free=route.host.tr.free, busy=route.host.engaged,
                    scaffold=route.cap.scaffold, enzyme=route.helicase.active, capped=route.host.template),
)
start: dict[Stock, Quantity] = {engaged: 0 * U, opened: 0 * U}
