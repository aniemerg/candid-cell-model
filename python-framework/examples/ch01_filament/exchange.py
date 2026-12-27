"""Addition and loss of actin at one filament end."""

from cellmodel import (
    Component,
    PublishedFlag,
    Stock,
    T,
    U,
    flow,
    open_question,
    parameter,
    reads_amount,
    reads_flag,
    when,
)


class Exchange(Component):
    source = "Second edition, chapter 1 and the authoring reference. Both rates are invented."

    capped: PublishedFlag = reads_flag()  # may material be added or lost at this end?
    filament: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)

    addition = parameter(2 * U / T, nonnegative=True)
    loss = parameter(1 * U / T, nonnegative=True)

    permitted = ~capped & (filament > 0) & (supply > 0)

    add = flow(source=supply, target=filament, rate=when(permitted, addition), publish_total=True)
    remove = flow(source=filament, target=supply, rate=when(permitted, loss), publish_total=True)

    sharing = open_question(
        "If another process claims the same stock, which policy shares it?",
        about=[filament, supply],
    )
