"""Reserve the initiating PER1 E-box footprint with a DEC1 dimer.

O14503, PMID 12397359 supports repression of CLOCK:BMAL1-dependent
Per1 promoter output and E-box competition. Use the existing DEC1
homodimer. One occupied motif prevents the concerted first tandem
capture in l07_per1_load. Extend exclusion to NPAS2 by shared use of
that footprint. No displacement of already recruited complexes or
inhibition of the independent DBP contribution is assumed.

At matched translated DEC1 compare limiting CLOCK with and without
an accessible DEC2 promoter. Follow PER1 four-dimer occupancy, newly
exported PER1 message and RBM4 availability. Include the blocked state
in the original 0.001 U locus and count two DEC1 chains while bound.
Leave the existing PER1 allocation and all donor stocks unchanged.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_dec1 import DecBinding, dimer
from runs.contributions.l07_per1_load import site
from runs.nuclear_inventory import cell, nucleus


class DecOneExclusion(DecBinding):
    source = "Borrow DEC1 autorepression 1/(U T) open-dependent capture and 2 T mean dwell."


blocked = cell.stock(nucleus, "per1_dec1_homodimer", U)
parts: tuple[Component, ...] = (
    DecOneExclusion(free=dimer, vacant=site, bound=blocked, opened=ac.opened, closed=ac.closed),
)
start: dict[Stock, Quantity] = {blocked: 0 * U}
