"""Two transfers. Each author says how fast, and what one unit of accepted work moves."""

from cellmodel import (
    Component,
    Quantity,
    Stock,
    T,
    U,
    flow,
    PublishedFlag,
    function,
    parameter,
    reads_amount,
    reads_flag,
)


@function(units_of="slow")
def pump_request(
    cytoplasm: Quantity, phosphorylated: bool, slow: Quantity, fast: Quantity
) -> Quantity:
    """While C is positive, request by the form of PLN. Request nothing from an empty source."""
    if cytoplasm.value <= 0:
        return slow * 0
    return fast if phosphorylated else slow


class Pump(Component):
    source = "The record gives no rate for either form. Both rates are teaching choices."

    cytoplasm: Stock = reads_amount(U)  # C
    reticulum: Stock = reads_amount(U)  # S
    phosphorylated: PublishedFlag = reads_flag()  # the selected form of PLN, fixed for a run

    unphosphorylated_rate = parameter(1 * U / T)
    phosphorylated_rate = parameter(2 * U / T)

    pump = flow(
        source=cytoplasm,
        target=reticulum,
        rate=pump_request.of(cytoplasm, phosphorylated, unphosphorylated_rate, phosphorylated_rate),
        publish_total=True,  # P, the cumulative amount pumped
    )


class ReturnPath(Component):
    source = "The return path is a teaching choice."

    cytoplasm: Stock = reads_amount(U)
    reticulum: Stock = reads_amount(U)

    fraction = parameter(0.5 / T)

    back = flow(
        source=reticulum,
        target=cytoplasm,
        rate=fraction * reticulum,  # half the current S per T
        publish_total=True,  # R, the cumulative amount returned
    )
