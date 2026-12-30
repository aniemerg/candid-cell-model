"""MOG1-sensitive ER exit into the PKP2 ventricular channel reserve.

Q9HD47 PMID 18184654 supports direct MOG1-Nav1.5 association.
PMC6168416 supports SAR1A/B involvement in forward trafficking.
Resolve a preassembled beta1-associated ER subset before coat capture.
In comparisons move a matched cohort out of the original reserve,
which is already competent for disc delivery. Leave the existing
unassisted SCN5A assembly route and disc conductance unchanged.

At fixed coat supply compare disc delivery and competing COPII cargo
with and without mobile MOG1. Count one pore and beta1 in each new
cargo state, one MOG1 during engagement, one coat in loaded only.
Assume competent SAR1 and rapid MOG1 recycling upon coat capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_copii import free
from runs.contributions.l12_pkp2 import reserve
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MogExport(Component):
    source = (
        "Map ER and post-ER states to cytosolic bookkeeping. Assume "
        "1 T unit-input encounter and 2 T residence. Borrow COPII "
        "0.9/(U T) capture, 1.6/T uncoating and 0.8/T delivery to "
        "competent reserve with implicit nucleotide costs. Fixed "
        "trafficking cofactor subset over a short pulse."
    )
    er: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=limit * bound, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bud = parameter(0.9 / (U * T), nonnegative=True)
    uncoat = parameter(1.6 / T, nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    engage = cycle(rate=capture * er * adapter, per_cycle=[move(1, er, bound), spend(1, adapter)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, er), form(1, adapter)])
    sort = cycle(rate=bud * bound * coat,
                 per_cycle=[move(1, bound, loaded), spend(1, coat), form(1, adapter)], publish_extent=True)
    strip = cycle(rate=uncoat * loaded, per_cycle=[move(1, loaded, outbound), form(1, coat)])
    deliver = flow(source=outbound, target=reserve, rate=transit * outbound, publish_total=True)


er, adapter, bound, loaded, outbound = (
    cell.stock(cytosol, name, U) for name in (
        "er_nav15_beta1", "mobile_mog1", "er_nav15_mog1", "copii_nav15", "outbound_nav15",
    )
)
parts: tuple[Component, ...] = (
    MogExport(er=er, adapter=adapter, bound=bound, coat=free, loaded=loaded,
              outbound=outbound, reserve=reserve),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, adapter, bound, loaded, outbound)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=adapter).named("bl_l01_rangrf_adapter_access"),
)
