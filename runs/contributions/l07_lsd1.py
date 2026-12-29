"""CoREST KDM1A returns K4 sites to the KMT2A cycle.

UniProt O60341 isoform 1, RHEA:60244. Two oxidative removals via
me1. Buffer oxygen and water and retain FAD on the RCOR1 complex.
Track one formaldehyde and one peroxide equivalent per oxidation.
Supply and loss are already owned by l07_corest. Assume accessible
K4 tails independent of optional K27 targeting, with no linked
K9 acetylation or S10 phosphorylation on the assayed tail.

PMID 16223729, human LSD1 with long H3 N-terminal peptide substrates.
Reported Km 3 µM (me1), 4.2 µM (me2), product peptide Ki 1.8 µM.
Borrow only ratios, setting apparent chromatin me1 half-saturation
to 1 U in isolation. No conversion of bulk U to nuclear concentration.
Assume competitive product binding and mutually exclusive substrate
occupancy. The combined rate cannot exceed turnover times active enzyme.

Compare matched KMT2A with different CoREST supply. Each me2 removal
reduces the SAGA recruitment signal and restores a PHIP-readable me1
site until the next turnover. Total me0+me1+me2 remains four U.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_corest import corest
from runs.contributions.l07_kmt2a import me0, me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class K4Oxidation(Component):
    source = "PMID 16223729. Assume equal 0.5/T limiting turnover on the KDM4A reference timescale."
    active: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _mono = mono / (1 * U)
    _di = di / (1.4 * U)
    _capacity = turnover * active / (1 + _mono + _di + zero / (0.6 * U))
    first = cycle(rate=_capacity * _di,
                  per_cycle=[move(1, di, mono), form(1, carbon), form(1, oxidant)], publish_extent=True)
    second = cycle(rate=_capacity * _mono,
                   per_cycle=[move(1, mono, zero), form(1, carbon), form(1, oxidant)], publish_extent=True)


released = cell.stock(nucleus, "kdm1a_formaldehyde", U)
peroxide = cell.stock(nucleus, "kdm1a_peroxide_equivalents", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=me1).named("h3k4_me1_access"),
    K4Oxidation(active=corest, zero=me0, mono=me1, di=me2, carbon=released, oxidant=peroxide),
)
start: dict[Stock, Quantity] = {released: 0 * U, peroxide: 0 * U}
