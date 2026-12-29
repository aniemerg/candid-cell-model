"""PMID 24327956. PP2Ce dephosphorylates IRE1, with elevated
basal IRE1 phosphorylation upon phosphatase loss in mouse cells.
Extrapolate the biochemical direction to human ER-facing dimers,
without assigning a universal sign to later transcriptional responses.
Treat the existing buffered reset as residual non-PPM1L activity.
Resolve a supplied ER PPM1L pulse shared with CERT as an extra route.

At equal XBP1u, RTCB and IRE1 inputs compare 0 and 1 U PPM1L for
excised intron and XBP1s available to PCYT1A. Count one dimer in
either state and two phosphates per marked dimer. Include ordinary
loss of free dimers. No phosphatase loss in turnover of substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l11_ern1 as sensor, l11_ppm1l as er
from runs.contributions.l09_turnover import Access


class SensorPhosphatase(Component):
    source = (
        "Assume rapid paired hydrolysis with buffered water and metals. "
        "Match the buffered reset at 1 U active ER PPM1L."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    removal = parameter(0.5 / (U * T), nonnegative=True)
    reset = cycle(rate=removal * enzyme * marked,
                  per_cycle=[move(1, marked, dimer), form(2, phosphate)], publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=sensor.dimer).named("ern1_activation_access"),
    Access(pool=sensor.marked).named("ern1_reset_access"),
    SensorPhosphatase(enzyme=er.phosphatase, marked=sensor.marked, dimer=sensor.dimer,
                      phosphate=sensor.phosphate_c),
)
start: dict[Stock, Quantity] = {}
