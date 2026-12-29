"""A second H3K4 eraser competes with CoREST and KMT2A.

Q8NB78 RHEA:60244. PMID 30970244 Table 1, human LSD2 H3 tail
peptides without NPAC linker at zero added salt, reports apparent
Km 1.34 µM for me1 and 0.99 µM for me2. Use their ratio only,
setting the isolated me1 half-scale to 1 U as for l07_lsd1. The same
study supports NPAC for nucleosome access. Count mature nuclear
NPAC-associated, FAD-loaded catalytic units. One unit means one
accessible enzyme site independent of NPAC oligomerization. No
separate free LSD2 flux or assumed LSD1 product inhibition.

Compare 0 and 0.1 U extra complex on equal K4me2 pulses taken out
of me0. Both erasers expose me1 for PHIP and reduce SAGA stimulation,
then clear me1. Track first minus second extent for this contribution
to me1. Both steps together yield two carbon and two peroxide equivalents
per fully cleared me2. Oxygen and water buffered as in l07_lsd1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_kmt2a import me0, me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class NpacDemethylation(Component):
    source = (
        "PMID 30970244. Assume competitive substrate occupancy with a "
        "shared 0.5/T turnover ceiling borrowed from LSD1. Peptide "
        "turnovers are not absolute nuclear rates."
    )
    enzyme: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    half_mono = parameter(1 * U, within=(0.001, 1000))
    half_di = parameter((0.99 / 1.34) * U, within=(0.001, 1000))
    _m = mono / half_mono
    _d = di / half_di
    _scale = activity * enzyme / (1 + _m + _d)
    first = cycle(
        rate=_scale * _d,
        per_cycle=[move(1, di, mono), form(1, carbon), form(1, peroxide)], publish_extent=True,
    )
    second = cycle(
        rate=_scale * _m,
        per_cycle=[move(1, mono, zero), form(1, carbon), form(1, peroxide)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_kdm1b_npac", U)
carbon = cell.stock(nucleus, "kdm1b_formaldehyde", U)
peroxide = cell.stock(nucleus, "kdm1b_peroxide_equivalents", U)
start: dict[Stock, Quantity] = {active: 0 * U, carbon: 0 * U, peroxide: 0 * U}
eraser = NpacDemethylation(enzyme=active, zero=me0, mono=me1, di=me2, carbon=carbon, peroxide=peroxide)
parts: tuple[Component, ...] = (
    eraser, RemodelerAccess(pool=me2).named("h3k4_me2_access"),
    pt.synthesis(active, 0 * U / T, source="Optional NPAC complex supply including FAD loading."),
    pt.degradation(active, 0.1 / T, source="Borrow CoREST 10 T mean active lifetime."),
)
