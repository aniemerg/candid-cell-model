"""Return a reusable protein cohort to the surface, independently of motor reset."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_cargo import internalized, surface


class EndocyticRecycling(Component):
    source = (
        "R03 Q15907 RAB11B row 444208 (IMP, endocytic recycling) and "
        "444238 (ISS, recycling endosome). Assume all tracked MYO6 cargo "
        "is eligible for return via an implicit recycling compartment. "
        "Pool sorting and return at a synthetic first-order rate with "
        "constant RAB11B activity. Cargo identity and route are hypothetical."
    )
    inside: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    rate = parameter(0.4 / T, nonnegative=True)
    restore = flow(source=inside, target=exposed, rate=rate * inside, publish_total=True)


recycling = EndocyticRecycling(inside=internalized, exposed=surface)
parts: tuple[Component, ...] = (recycling,)
start: dict[Stock, Quantity] = {}
