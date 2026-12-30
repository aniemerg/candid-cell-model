"""Finite assembly from two identical building blocks, in amounts of particles."""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend


class Pair(Component):
    """The pair contains two units of the input, which can itself be a dimer."""

    source = (
        "Illustrative dilute association with a symmetry factor for identical "
        "units and first-order dissociation. Neither constant is measured."
    )
    unit: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    combine = cycle(
        rate=0.5 * association * unit * unit,
        per_cycle=[spend(2, unit), form(1, pair)],
        publish_extent=True,
    )
    separate = cycle(
        rate=dissociation * pair,
        per_cycle=[spend(1, pair), form(2, unit)],
        publish_extent=True,
    )
