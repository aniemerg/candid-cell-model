"""P50222. PMC2659797 supports MEOX2 activation of INK4A in
human fibroblasts. Share l02_zrf1's finite transcript allotment
with the independent ZRF1-responsive route. Select p16 rather
than the alternative ARF product. Compare miR-24 occupancy and
new p16 at equal allotment and guide input. Count bound, nuclear
and TAP-loaded states once each in the existing message balance.
The bound allotment holds one MEOX2 until escape or transcription.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_zrf1 import reserve, message
from runs.contributions.l04_adar2 import HostDelivery, tap
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MeoxCommitment(Component):
    source = (
        "Treat one funded transcript opportunity as a single-use "
        "promoter encounter. Assume 1/(U T) capture and 2 T dwell "
        "as for HOXD3. Borrow ZRF1 0.5/T completion at unit input "
        "and resolve export separately. No extra Pol II allocation."
    )
    factor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    completion = parameter(0.5 / T, nonnegative=True)
    occupy = cycle(rate=on * factor * available,
                   per_cycle=[move(1, available, bound), spend(1, factor)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, available), form(1, factor)])
    transcribe = cycle(rate=completion * bound,
                       per_cycle=[move(1, bound, nuclear), form(1, factor)], publish_extent=True)


factor, bound, nuclear, loaded = states = tuple(
    cell.stock(nucleus, name, U) for name in
    ("free_meox2", "meox2_p16ink4a", "nuclear_p16ink4a_message", "tap_p16ink4a")
)
parts: tuple[Component, ...] = (
    MeoxCommitment(factor=factor, available=reserve, bound=bound, nuclear=nuclear),
    HostDelivery(nuclear=nuclear, receptor=tap.pair, loaded=loaded, message=message).named("p16ink4a_export"),
    Access(pool=reserve).named("p16ink4a_allotment_access"),
    Access(pool=factor).named("meox2_access"),
    Access(pool=bound).named("meox2_p16_access"),
    synthesis(factor, 0 * U / T, source="Optional nuclear fibroblast MEOX2 supply."),
    degradation(factor, 0.05 / T, source="Assume 20 T mean free lifetime as for HOXD3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
