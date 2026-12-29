"""SLC38A6 Q8IZM9 RHEA:73419. PMID 33503881 tracer uptake
and trafficking support glutamine and glutamate recognition and
sodium-dependent removal with caveolin. Resolve glutamine flux in
a glutamine-only pulse. Assume negligible extracellular glutamate
and an inward drive. Sodium dependence of trafficking alone does
not establish net ion cotransport.

Compare QARS1 substrate after the same finite pulse with rapid
versus slow retrieval. Count glutamine on both sides and in charged
tRNA plus other sinks. Internalized complexes hold one surface site
and one SNAT6 each. Omit new synthesis over this short interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_snat1 import glutamine, outside
from runs.contributions.l10_nak import sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SynapticUptake(Component):
    source = (
        "Borrow SNAT1 0.3 U glutamine scale and 0.3/T uptake limit. "
        "Assume one available caveolin site equivalent per complex, "
        "3 U Na midpoint and 1/T maximal retrieval at unit free sites. "
        "Assume return after 5 T. Site equivalents are not monomers."
    )
    active: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    na: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    retrieval = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(0.2 / T, nonnegative=True)
    _occupied = active * bath / (0.3 * U + bath)
    uptake = flow(source=bath, target=cyt, rate=turnover * _occupied, publish_total=True)
    withdraw = cycle(rate=retrieval * _occupied * sites * na / (3 * U + na),
                     per_cycle=[move(1, active, internal), spend(1, sites)], publish_extent=True)
    recycle = cycle(rate=recycling * internal, per_cycle=[move(1, internal, active), form(1, sites)])


active = cell.stock(cytosol, "surface_snat6", U)
sites = cell.stock(cytosol, "snat6_caveolin_sites", U)
internal = cell.stock(cytosol, "internal_snat6_caveolin", U)
route = SynapticUptake(active=active, sites=sites, internal=internal, na=sodium_out,
                       bath=outside, cyt=glutamine)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {active: 0 * U, sites: 0 * U, internal: 0 * U}
