"""Processed alpha1-microglobulin diverts heme from LRP1 delivery.

At matched total carrier replace a fraction of intact A1M with the
truncated form. Count one heme equivalent in both early and rearranged
complexes, retaining iron in the unresolved chromophore inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l11_a1m import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TruncatedCapture(Component):
    source = (
        "Reactome R-HSA-2168881 PMID 11877257 human processed A1M "
        "binds heme with a time-dependent spectral change. Treat this "
        "as a stable protein-associated product without assigning "
        "cleavage chemistry. Supply already truncated carrier. Borrow "
        "intact A1M first binding rate and assume slower 0.25/T "
        "rearrangement with negligible dissociation over the pulse."
    )
    free: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    rearranged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    conversion = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=binding * free * carrier,
                 per_cycle=[move(1, carrier, complexed), spend(1, free)], publish_extent=True)
    age = flow(source=complexed, target=rearranged, rate=conversion * complexed, publish_total=True)


truncated, bound, product = (
    cell.stock(cytosol, name, U) for name in ("external_truncated_a1m", "ta1m_heme", "ta1m_chromophore")
)
parts: tuple[Component, ...] = (
    TruncatedCapture(free=outside, carrier=truncated, complexed=bound, rearranged=product),
)
start: dict[Stock, Quantity] = {truncated: 0 * U, bound: 0 * U, product: 0 * U}
