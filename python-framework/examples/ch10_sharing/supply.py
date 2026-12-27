"""Two claimants publish their demand. The supply's owner publishes how demand becomes grants."""

from cellmodel import (
    Component,
    Flow,
    Stock,
    T,
    U,
    flow,
    parameter,
    priority,
    proportional,
    reads_amount,
    reads_flow,
    share,
    when,
)


class Claimant(Component):
    source = "Fictional teaching accounts A and C. The excerpt supplies no conversion or policy."

    supply: Stock = reads_amount(U)
    work: Stock = reads_amount(U)  # one unit of work is credited for each U granted

    request = parameter(2 * U / T, nonnegative=True)

    use = flow(source=supply, target=work, rate=when(supply > 0, request), publish_total=True)


class Pool(Component):
    source = "The owner of the common supply. Capacity and policy are teaching choices."

    supply: Stock = reads_amount(U)

    ceiling = parameter(2 * U / T, nonnegative=True)

    sharing = share(
        supply,
        capacity=when(supply > 0, ceiling),  # 2 U/T while stocked, zero when empty
        grant=proportional,  # multiply each request by min(1, capacity / total requested)
    )


class PriorityPool(Component):
    source = "The same supply with a different policy. The first claimant has priority."

    supply: Stock = reads_amount(U)
    first: Flow = reads_flow(U / T)

    ceiling = parameter(2 * U / T, nonnegative=True)

    sharing = share(supply, capacity=when(supply > 0, ceiling), grant=priority(first))
