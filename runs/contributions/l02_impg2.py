"""Photoreceptor cohort. Q9BZV3 PMID 10702256 and mouse retina
doi:10.1038/s41598-022-19910-1. Resolve SEA cleavage, inner segment
membrane retention and IMPG1-dependent localization of extracellular
IMPG2 at outer segments. Assume HA binding by this released domain.
Use HAS1 output as available local polymer with cartilage inputs off.
Compare free HA across IMPG1 pulses. One membrane stub per released
domain and five disaccharides per HA-bound domain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_has1 import repeats
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhotoreceptorMatrix(Component):
    source = (
        "Pool cleavage and separation in 1 T. Treat IMPG1 as an "
        "immobile permissive scaffold with 1 T redistribution at 1 U. "
        "Borrow single-site aggrecan footprint, 1/(U T) capture per "
        "footprint and 2 T residence without inferring affinity."
    )
    precursor: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    ha: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    processing = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    split = cycle(rate=processing * precursor,
                  per_cycle=[move(1, precursor, membrane), form(1, inner)])
    localize = flow(source=inner, target=outer, rate=transit * scaffold * inner)
    bind = cycle(rate=capture * outer * ha / 5,
                 per_cycle=[move(1, outer, held), spend(5, ha)], publish_extent=True)
    detach = cycle(rate=off * held, per_cycle=[move(1, held, outer), form(5, ha)])


precursor, membrane, inner, scaffold, outer, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "impg2_intact", "impg2_membrane", "impg2_inner", "impg1_matrix", "impg2_outer", "impg2_ha",
    )
)
parts: tuple[Component, ...] = (
    PhotoreceptorMatrix(precursor=precursor, membrane=membrane, inner=inner,
                        scaffold=scaffold, outer=outer, ha=repeats, held=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
