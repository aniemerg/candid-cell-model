"""Q9Y6A4. PMC6936269 shows alternating FAP20 and PACRG with
one PACRG gap per 96 nm near N-DRC. Borrow twelve 8 nm positions
and eleven PACRG from algal doublets for this human scenario.
PMC6727744 supports coupling to dynein sliding. No human ATPase
measurement inferred. Apply only to newly formed A/B repeats.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_outer_doublet import complete
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_saxo1 import junction
from runs.nuclear_inventory import cell


class InnerJunction(Component):
    source = (
        "Treat complete A/B segments as permissive for inner junction "
        "maturation. Assume stable cooperative completion in 1 T at "
        "one repeat supply of both partners. Existing repeat sites "
        "remain accessible. No additional tubulin or arm recruitment."
    )
    segment: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    finish = cycle(rate=assembly * segment * (small / 12) * (partner / 11),
                   per_cycle=[move(1, segment, joined), spend(12, small), spend(11, partner)],
                   publish_extent=True)


cfap20 = cell.stock(cilium, "available_cfap20", U)
pacrg = cell.stock(cilium, "available_pacrg", U)
parts: tuple[Component, ...] = (
    InnerJunction(segment=complete, small=cfap20, partner=pacrg, joined=junction),
)
# Compare beat demand at equal track and motor supply. Sum complete and
# junction for doublets. Count twelve CFAP20 per joined repeat.
start: dict[Stock, Quantity] = {cfap20: 0 * U, pacrg: 0 * U}
