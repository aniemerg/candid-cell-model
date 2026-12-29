"""Compare SCARF1 occupancy and lysosomal ester arrival after a
shared dilute oxidized LDL pulse with varying COLEC12 site supply.
Surface-bound and internal each hold one tracer and one site. Vacant
endosomal sites must return before another round of capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_msr1 import particle, ester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollectinUptake(Component):
    source = (
        "R-HSA-2981040 and PMID 21723916 human endothelial CL-P1 "
        "context. Assume one effective site per tracer-bearing particle. "
        "Borrow MSR1 capture and escape, split 2 T uptake into two "
        "equal stages, then allow 1 T site return. Assume productive "
        "sorting to LIPA. Use l11_stab1 particle access. Hepatocyte "
        "APOB abundance cannot set outside endothelial tracer input."
    )
    outside: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    choice = share(bound, capacity=limit * bound, grant=proportional)
    bind = cycle(rate=capture * outside * site,
                 per_cycle=[move(1, outside, bound), spend(1, site)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, outside), form(1, site)])
    uptake = flow(source=bound, target=internal, rate=transit * bound, publish_total=True)
    sort = cycle(rate=transit * internal, per_cycle=[move(1, internal, delivered), form(1, vacant)])
    recycle = flow(source=vacant, target=site, rate=recovery * vacant, publish_total=True)


site, bound, internal, vacant = (
    cell.stock(cytosol, name, U) for name in (
        "surface_colec12", "colec12_oxldl", "endosomal_colec12_oxldl", "endosomal_colec12",
    )
)
parts: tuple[Component, ...] = (
    CollectinUptake(outside=particle, site=site, bound=bound, internal=internal,
                    vacant=vacant, delivered=ester),
    synthesis(site, 0 * U / T, source="Optional endothelial surface pulse."),
    degradation(site, 0.1 / T, source="Assume 10 T free lifetime like the LIPA route."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, internal, vacant)}
