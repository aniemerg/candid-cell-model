"""Human-GEM 2.2.0 MAR03992 (CC BY 4.0), P00387.
Keep l05_cyb5r3 forward supply. Compare DEGS2 and SCD1
availability of ferrous b5 at fixed enzyme and high NAD+
with reverse activity absent or small. Two one-electron
carriers per NADH in either direction. No free FAD transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l05_cyb5r3 as ref


class B5Return(Component):
    source = (
        "MAR03992 reverse as a sensitivity term only. Borrow l05_cyb5r3 "
        "rapid second electron transfer and mirror saturation scales. "
        "Set 0.001 times forward maximum for strong forward bias, "
        "not a measured equilibrium or physiological reverse flux. "
        "Buffer H+. Preserve ER enzyme supply and lifetime because "
        "hepatocyte gene turnover mixes forms."
    )
    enzyme: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    maximum = parameter(0.003 / T, nonnegative=True)
    reverse = cycle(
        rate=maximum * enzyme * ferrous / (2 * U + ferrous) * nad / (0.5 * U + nad),
        per_cycle=[move(2, ferrous, ferric), move(1, nad, nadh)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    B5Return(enzyme=ref.active, ferric=ref.oxidized, ferrous=ref.reduced, nad=ref.nad, nadh=ref.nadh),
)
start: dict[Stock, Quantity] = {}
