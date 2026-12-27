"""A colleague's RNA flows, and repression added as a control without editing them."""

from cellmodel import (
    Component,
    Flow,
    Quantity,
    Stock,
    amol,
    control,
    external,
    flow,
    function,
    parameter,
    reads_amount,
    reads_flow,
    s,
    signal,
)


class Turnover(Component):
    source = "A hypothetical RNA model. Every number is a teaching choice."

    rna: Stock = reads_amount(amol)

    synthesis = parameter(2 * amol / s)
    loss = parameter(0.25 / s)

    make = flow(source=external("precursors"), target=rna, rate=synthesis)
    remove = flow(source=rna, target=external("products"), rate=loss * rna)


@function(units_of="baseline")
def adjust(baseline: Quantity, switch: bool, scale: Quantity) -> Quantity:
    """Accepts a nonnegative rate, a truth value and a dimensionless factor."""
    if baseline.value < 0:
        raise ValueError("The baseline rate cannot be negative.")
    return baseline * scale if switch else baseline


class Repression(Component):
    source = (
        "An overnight expression record connects GLI3R with repression of GLI1 expression. "
        "The affected result and the numerical response are the model author's choices."
    )

    target: Flow = reads_flow(amol / s)

    scale = parameter(0.25, within=(0, 1))
    switch = signal(False, then=[(1 * s, True)])  # off until 1 s, on from 1 s

    repression = control(target=target, replace=adjust.of(target.baseline, switch, scale))
