"""Join a third contributor to the two from chapter 1, then make the authors disagree."""

from cellmodel import Cell, T, U, at, compose, either_order, first, history, nothing, run
from examples.ch01_filament.cells import E, F, actin_in_F, actin_in_L, exchange, patch, skeleton

from . import expected
from .final_only import FinalAmount
from .marker import Marker

added = Cell("marker_subjects", source="The marker author's own subject.")
M = added.subject("M", "marker")

marker = Marker(marker=M, end=E, capped=skeleton.capped, size=actin_in_F, supply=actin_in_L)

model = compose(patch, skeleton, exchange, added, marker)

first_start = run(
    model,
    label="membrane example, first start",
    until=3 * T,
    start={
        actin_in_F: 4 * U,
        actin_in_L: 4 * U,
        skeleton.partner: nothing,  # S separate
        skeleton.bound: False,  # A unbound
        skeleton.capped: False,  # E uncapped
        marker.holder: nothing,  # marker free
    },
    waits_start_at_zero=True,
    observe=[
        at(1 * T, actin_in_F, actin_in_L, skeleton.capped, marker.holder),
        at(3 * T, actin_in_F, actin_in_L, skeleton.capped, marker.holder),
        history(marker.attach.history, exchange.add.total, exchange.remove.total),
    ],
    expectations=expected.FIRST_START,
)

# Compare: change S from separate to associated at opening.
edited_start = first_start.changing(
    {skeleton.partner: F},
    label="membrane example, edited start",
    expectations=expected.EDITED_START,
)

# Make the authors disagree on purpose. At 6 U the marker and the cap come due together.
tie = first_start.with_parameters({marker.threshold: 6 * U}, label="threshold 6 U")
cap_first = tie.with_rules(first(skeleton.cap, then=marker.attach))
marker_first = tie.with_rules(first(marker.attach, then=skeleton.cap))
both_kept = tie.with_rules(either_order(skeleton.cap, marker.attach))

# Replace one law. Every declaration still checks. Only execution shows the changed answer.
equal_rates = first_start.with_parameters(
    {exchange.addition: 1 * U / T, exchange.loss: 1 * U / T},
    label="both rates 1 U/T",
    expectations=expected.EQUAL_RATES,
)

# Replace the exchange page with its final amount. The check names who lost which answer.
final_amount_only = first_start.with_model(
    model.replacing("exchange", FinalAmount(filament=actin_in_F).named("final_amount")),
    label="exchange replaced by its final amount",
)
