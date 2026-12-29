"""Q9Y2D8. PMID 24356449 links human SSX2IP to efficient satellite
and basal CEP290 accumulation. Assume a productive PCM1 visit as one
possible path linking these observations. Direct mobile installation
remains available. No claim of direct binding or obligatory transit.

With limiting distal positions and matched mobile CEP290 compare
NPHP5 capture with and without competent SSX2IP. Count visiting in
each of PCM1, SSX2IP and CEP290 totals. Only installation consumes
a distal vacancy, returning the two satellite factors intact.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, spend, form, parameter, reads_amount
from runs.contributions.l01_cep290 import free, position
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nphp5 import sites
from runs.contributions.l12_c2cd3_capture import slots, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteVisit(Component):
    source = (
        "One competent SSX2IP and PCM1 slot per CEP290 visit. Transfer "
        "the 1 U track half-effect, 1 T unit encounter and 1 T escape "
        "scales of l01_cep290. Assume 1 T transfer at 1 U vacancies."
    )
    adapter: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    installed: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    arrive = cycle(rate=capture * adapter * mobile * vacant * tracks / (tracks + 1 * U),
                   per_cycle=[move(1, mobile, loaded), spend(1, adapter), spend(1, vacant)])
    leave = cycle(rate=off * loaded,
                  per_cycle=[move(1, loaded, mobile), form(1, adapter), form(1, vacant)])
    install = cycle(rate=handoff * loaded * distal, publish_extent=True,
                    per_cycle=[move(1, loaded, installed), spend(1, distal),
                               form(1, adapter), form(1, vacant)])


available = cell.stock(cytosol, "satellite_competent_ssx2ip", U)
visiting = cell.stock(cytosol, "ssx2ip_pcm1_cep290_visit", U)
parts: tuple[Component, ...] = (
    SatelliteVisit(adapter=available, mobile=free, tracks=polymer, vacant=slots,
                   loaded=visiting, distal=position, installed=sites),
    # l02_wrap73_ssx2ip also draws on the competent SSX2IP pool.
    Access(pool=available).named("competent_ssx2ip_access"),
    Access(pool=position).named("distal_cep290_position_access"),
    Access(pool=visiting).named("ssx2ip_visit_access"),
)
start: dict[Stock, Quantity] = {available: 0 * U, visiting: 0 * U}
