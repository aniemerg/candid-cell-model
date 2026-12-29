"""At matched neuronal NHE5 input compare Na/K pump and MCT1 flux
with and without SCAMP2. Count one NHE5 and SCAMP2 per complex.
Each surface exchange moves one Na and one H in opposite directions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active
from runs.contributions.l08_nhe1 import SurfaceExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NheTraffic(Component):
    source = (
        "Q14940 RHEA:29419, PMID 19276089. Heterologous expression "
        "supports ARF6-dependent SCAMP2 enhancement of NHE5 surface "
        "targeting. Track this increment alone with one adaptor per "
        "carrier. Assume ARF6 permissive at the surface, leaving its "
        "hydrolysis with ARAP2. Borrow EPI64 encounter and escape, "
        "1 T delivery at unit active ARF6 and 2 T surface residence. "
        "Apply NHE1 reversible exchange only after delivery."
    )
    internal: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(internal, capacity=ceiling * internal, grant=proportional)
    exits = share(bound, capacity=ceiling * bound, grant=proportional)
    bind = cycle(rate=binding * internal * adaptor,
                 per_cycle=[move(1, internal, bound), spend(1, adaptor)])
    leave = cycle(rate=escape * bound,
                  per_cycle=[move(1, bound, internal), form(1, adaptor)])
    deliver = cycle(rate=delivery * arf * bound,
                    per_cycle=[move(1, bound, surface), form(1, adaptor)], publish_extent=True)
    recycle = flow(source=surface, target=internal, rate=retrieval * surface)


internal, adaptor, bound, surface = (
    cell.stock(cytosol, name, U) for name in (
        "recycling_nhe5", "available_scamp2", "scamp2_nhe5", "surface_nhe5",
    )
)
parts: tuple[Component, ...] = (
    NheTraffic(internal=internal, adaptor=adaptor, bound=bound, arf=active, surface=surface),
    # Policy declared with the stock, in this owner's file: the NHE5 binding
    # above and the SCAMP1-SCAMP2 assembly in l11b_scamp1_scamp2 both draw on
    # the free SCAMP2 pool.
    Access(pool=adaptor).named("available_scamp2_access"),
    SurfaceExchange(carrier=surface, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out).named("nhe5_exchange"),
    synthesis(internal, 0 * U / T, source="Optional neuronal delivery pulse."),
    degradation(internal, 0.1 / T, source="Borrow NHE1 lifetime for free recycling carrier."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (internal, adaptor, bound, surface)}
