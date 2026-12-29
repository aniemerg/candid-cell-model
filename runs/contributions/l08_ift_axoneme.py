"""Motile cilium cohort with a changing axoneme and ATP supply.

Reactome R-HSA-5625416 and PMID 19450523 support kinesin-2 movement
along an axoneme. The reported ~2 micrometres/s is not converted to T
without a length calibration. Approximate available paths by the intact
fraction used for motile work in l12_saxo1. Keep the original ATP cost.
Compare tip arrival and turnaround at equal assembled train and ATP with
different SAXO1 at positive erosion. Stalled trains retain both motors.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_ift_train import train
from runs.contributions.l12_saxo1 import exposed, protected


class OutwardTrackAccess(Component):
    source = (
        "Assume one train-length passage per T at a full 1 U axoneme. "
        "Both exposed and protected paths support transit. Use the lower "
        "of ATP-driven demand and this geometric ceiling. Passage does "
        "not consume track and no specific acetylation effect is inferred."
    )
    trains: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    passage = parameter(1 / (U * T), nonnegative=True)
    access = share(trains, capacity=passage * trains * (exposed + protected), grant=proportional)


route = OutwardTrackAccess(trains=train, exposed=exposed, protected=protected)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
