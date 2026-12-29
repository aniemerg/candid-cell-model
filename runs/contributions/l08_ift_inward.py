"""Track-limited retrograde passage before basal unloading.

Reactome R-HSA-5625426 and R-HSA-5625416 give approximate retrograde
and anterograde speeds of 3 and 2 micrometres/s (PMID 19450523).
Borrow only the 3/2 ratio for equal path lengths in this illustrative
motile cohort. The ceiling applies at high ATP. At low ATP the distinct
ATP-driven l08_ift_return request can still set the rate.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_ift_axoneme import route as outward
from runs.contributions.l08_ift_return import train
from runs.contributions.l12_saxo1 import exposed, protected


class InwardTrackAccess(Component):
    source = (
        "Assume comparable structural support in each direction with "
        "independent paths and no collision cost. Scale the outward "
        "passage coefficient, keeping the speed ratio replaceable."
    )
    trains: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ratio = parameter(1.5, nonnegative=True)
    access = share(trains, capacity=ratio * outward.passage * trains * (exposed + protected),
                   grant=proportional)


# Pulse retrograde trains at different intact fractions and follow
# basal dissociation. Delayed trains retain IFT-A, IFT74/81 and dynein.
route = InwardTrackAccess(trains=train, exposed=exposed, protected=protected)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
