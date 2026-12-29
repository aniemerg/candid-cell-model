"""Human-GEM MAR03097 P09110 RHEA:31205, PMID 1679347.
Extend the chain-resolved peroxisomal C8 cohort one turn with
ACOX1, HSD17B4 and ACAA1. Retain the l06_c26 assumptions of low
combined occupancy and unit substrate timescale of 1 T as for
C10. The C6 ester is the existing hepatic NUDT7 substrate. Leave
the independent unspecified CROT input separate.

Compare CROT ester formation and NUDT7 phosphopantetheine supply
across carnitine availability. Each C8 to C6 plus acetyl consumes
one local free CoA, O2 and NAD+, producing one peroxide and NADH.
CROT instead returns one free CoA. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_nudt7 import donor as c6
from runs.contributions.l06_px_c12_to_c8 import c8, turn
from runs.contributions.l09_turnover import Access


steps, intermediates = turn(8, c8, c6)
parts: tuple[Component, ...] = (
    *steps,
    Access(pool=c8).named("peroxisomal_octanoyl_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in intermediates}
