"""Shared two-state teaching rule, independent of any cell or starting inventory."""

from cellmodel import Component, Stock, T, U, flow, parameter, reads_amount


class H3K27Marking(Component):
    """Only assembled PRC2 acts here. The catalyst remains available for further work."""

    source = "Q92800. Two H3K27 states, pooling all degrees of methylation."
    catalyst: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)

    activity = parameter(0.5 / (U * T), nonnegative=True)
    methylate = flow(
        source=unmarked,
        target=marked,
        rate=activity * catalyst * unmarked,
        publish_total=True,
    )
