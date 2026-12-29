"""R-HSA-5229132. PMID 20230749 supports APP sorting from TGN
to endosomes via AP4M1. PMC125733 supports ARF1 recruitment.
Track intact AP4B1:E1:M1:S1 units. Hepatocyte subunit counts do
not specify assembled, accessible AP4. Compare free APP at the
TGN and endosomal arrival, without assigning processing to cargo
in transit or predicting the net effect on cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_arf1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AP4Sorting(Component):
    source = (
        "Assume transient ARF1-GTP recruitment as in COPI. "
        "One APP per recruited adaptor. Borrow 1 T association "
        "at unit inputs, 2 T dissociation and 1 T transport, "
        "returning AP4 to the free pool at uncoating."
    )
    arf: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=association * arf * adaptor, per_cycle=[move(1, adaptor, localized)])
    detach = cycle(rate=release * localized, per_cycle=[move(1, localized, adaptor)])
    bind = cycle(rate=association * cargo * localized,
                 per_cycle=[move(1, localized, bound), spend(1, cargo)])
    escape = cycle(rate=release * bound, per_cycle=[move(1, bound, localized), form(1, cargo)])
    export = cycle(rate=transit * bound,
                   per_cycle=[move(1, bound, delivered), form(1, adaptor)], publish_extent=True)


free, local, app, bound, delivered = states = tuple(
    cell.stock(cytosol, "ap4_" + label, U)
    for label in ("available", "tgn", "tgn_app_substrate", "tgn_bound_app", "endosomal_app")
)
parts: tuple[Component, ...] = (
    AP4Sorting(arf=active, adaptor=free, localized=local, cargo=app, bound=bound, delivered=delivered),
    Access(pool=free).named("available_ap4_access"),
    Access(pool=local).named("tgn_ap4_access"),
    Access(pool=bound).named("ap4_app_access"),
    synthesis(free, 0 * U / T, source="Optional assembled AP4 pulse."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T relative to 1 T transit."),
)
# Free + local + bound counts AP4. App + bound + delivered counts APP.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
