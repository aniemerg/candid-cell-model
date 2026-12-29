"""MAR11775. PMID 15948717 reports higher labeled methylammonium
uptake in human AQP8-expressing oocytes. Choose neutral methylamine
as the transported species per GEM, not established by tracer uptake.
Exclude the protonated RHBG bath. Compare lysosomal trapping and acid
available to PAT1 as AQP8 supply varies with RHAG absent. Count
tracer in neutral bath, cytosolic base and trapped methylammonium.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_rhag import bath, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_aqp8 import channels


class AminePore(Component):
    source = (
        "Borrow the RHAG neutral tracer permeability at equal effective "
        "volumes. Restrict to dilute pulses, ignoring bulk water-volume "
        "feedback and competition with water. Reuse inserted pores."
    )
    pore: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside,
                 rate=rate * pore * downhill.of(outside, inside), publish_total=True)
    leave = flow(source=inside, target=outside,
                 rate=rate * pore * downhill.of(inside, outside), publish_total=True)


parts: tuple[Component, ...] = (
    AminePore(pore=channels, inside=free, outside=bath),
    Access(pool=bath).named("external_methylamine_access"),
)
start: dict[Stock, Quantity] = {}
