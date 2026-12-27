"""Write the cycle once. Transport, chemistry and charge all read the same extent of work."""

from cellmodel import (
    Component,
    Stock,
    amol,
    cycle,
    form,
    move,
    parameter,
    reads_amount,
    s,
    spend,
)


class Pump(Component):
    source = "The first edition's pump exercise. Rates, stocks and the clock are illustrative."

    na_inside: Stock = reads_amount(amol)
    na_outside: Stock = reads_amount(amol)
    k_inside: Stock = reads_amount(amol)
    k_outside: Stock = reads_amount(amol)
    atp: Stock = reads_amount(amol)
    water: Stock = reads_amount(amol)
    adp: Stock = reads_amount(amol)
    phosphate: Stock = reads_amount(amol)
    proton: Stock = reads_amount(amol)

    capacity = parameter(6 * amol / s, nonnegative=True)  # forward cycles at saturating ATP
    half = parameter(4 * amol)

    pump = cycle(
        rate=capacity * atp / (half + atp),
        per_cycle=[
            move(3, na_inside, na_outside),
            move(2, k_outside, k_inside),
            spend(1, atp),
            spend(1, water),
            form(1, adp),
            form(1, phosphate),
            form(1, proton),  # formed inside. It does not cross the membrane.
        ],
        publish_extent=True,  # X, in amol of forward cycles
    )


class Return(Component):
    source = "A separate sodium return, supplied with the exercise."

    na_inside: Stock = reads_amount(amol)
    na_outside: Stock = reads_amount(amol)

    back = cycle(
        rate=2 * amol / s,
        per_cycle=[move(1, na_outside, na_inside)],
        publish_extent=True,  # Y, in amol of sodium
    )
