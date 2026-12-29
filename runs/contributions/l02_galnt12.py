"""GalNAc-T12 co-recognition of two previously modified positions.

Q8IXK2. PMC6789641 Fig 3D reports similar catalytic efficiencies
for two singly primed reporters and an apparent Km 6 to 9 fold
lower for doubly primed substrate. Compare one new O site per
molecule. The one or two existing glycans are fixed context and
excluded from the count available for core 1 extension.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor, initiated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class DualRecognition(Component):
    source = (
        "Set lectin-side primer Km to 1 U. Match reported ~25% "
        "increase in Vmax for the catalytic-side primer with proportional "
        "Km change. Use sevenfold lower Km than lectin-only for dual "
        "engagement and catalytic-side Vmax. Borrow T16 unit donor "
        "scale and simple competing acceptor law at modest loads."
    )
    enzyme: Stock = reads_amount(U)
    remote: Stock = reads_amount(U)
    near: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reference = parameter(1 * U, within=(0.001, 1000))
    near_half = parameter(1.25 * U, within=(0.001, 1000))
    dual_half = parameter((1 / 7) * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(1.25, nonnegative=True)
    _a = remote / reference
    _b = near / near_half
    _c = dual / dual_half
    _available = activity * enzyme * donor / (1 + _a + _b + _c)
    lectin = cycle(rate=_available * _a,
                   per_cycle=[move(1, remote, product), move(1, donor, released)], publish_extent=True)
    catalytic = cycle(rate=_available * relative * _b,
                      per_cycle=[move(1, near, product), move(1, donor, released)], publish_extent=True)
    both = cycle(rate=_available * relative * _c,
                 per_cycle=[move(1, dual, product), move(1, donor, released)], publish_extent=True)


active = golgi_stock("active_galnt12")
remote, near, dual = (golgi_stock("galnt12_reporter_" + state) for state in ("remote", "near", "dual"))
route = DualRecognition(enzyme=active, remote=remote, near=near, dual=dual,
                         donor=donor, released=udp, product=initiated)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced unit Golgi delivery."),
    degradation(active, 0.05 / T, source="Borrow T16 illustrative 20 T lifetime."),
)
# Vary active T12 at equal numbers of reporters and compare UDP-GalNAc
# left for T10 and early core 1 formation. Dual engagement still spends
# one donor, forms one UDP and contributes one additional initiated site.
start: dict[Stock, Quantity] = {active: 1 * U, remote: 0 * U, near: 0 * U, dual: 0 * U}
