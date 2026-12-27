"""A replacement for the exchange page that declares the final filament amount and nothing else."""

from cellmodel import Component, Stock, T, U, reads_amount, supplies


class FinalAmount(Component):
    source = "Chapter 17, 'Replace one law'. The value is the paper answer for the first start."

    filament: Stock = reads_amount(U)

    final = supplies(filament, at=3 * T, value=6 * U)
