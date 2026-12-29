"""Q7Z4L5. PMID 27932497 reports GPR161 retention at human ciliary
tips without IFT139. Use the complete peripheral cohort assembled by
l08_ifta and carried in joint trains. Apply the constraint after BBSome
capture, separately from core-dependent entry. No direct binding inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_ift_inward import route
from runs.contributions.l08_ift_axoneme import route as outward
from runs.contributions.l08_ift_return import traffic, train
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_gpr161 import coated
from runs.contributions.l12_saxo1 import exposed, protected


class ReturnCapacity(Component):
    source = (
        "Assume one optional cargo equivalent per joint train and no "
        "extra motor cost. Use a smooth lower estimate of the ATP and "
        "track limits (both per T), ignoring competing ATP requests. "
        "A small assumed 0.01/T idle term keeps stalled rates defined."
    )
    trains: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    stabilized: Stock = reads_amount(U)
    idle = parameter(0.01 / T, nonnegative=True)
    slots = parameter(1, nonnegative=True)
    _motion = traffic.transit * fuel
    _track = route.ratio * outward.passage * (bare + stabilized)
    passage = share(cargo, capacity=slots * trains * _motion * _track / (_motion + _track + idle),
                    grant=proportional)


# Delayed exit retains coated receptor, BBSome and ARL6 together.
# Only l08_ift_return spends motor ATP and moves the train.
parts: tuple[Component, ...] = (
    ReturnCapacity(trains=train, cargo=coated, fuel=atp_c, bare=exposed, stabilized=protected),
)
start: dict[Stock, Quantity] = {}
