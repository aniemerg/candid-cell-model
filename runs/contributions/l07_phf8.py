"""PHF8 distinguishes linked K4me3:K9me2 from ordinary K9me2.

Q9UPP1, PMID 20023638. Use human peptide apparent Km 134 µM for
K9me2 alone versus 8 µM for K4me3 on the same substrate. Borrow
the ratio only, setting the first to 1 U. No global K4 recruitment
factor. For the linked pulse move equal 0.5 U out of KMT2A me0 and
SAGA k9_free into one doubly marked stock. For the comparison move
the same K9 amount to ordinary me2 and the K4 amount to me3. No
methyl groups synthesized by initialization.

On first linked removal return K4me3 unchanged to independent K4
accounting and K9me1 to the KDM3A reader pool. Subsequent positions
are no longer tracked jointly. Both K4 and K9 totals include one
copy of each remaining linked site. Compare G9a probe occupancy
and K9 availability to SAGA at equal PHF8 and 2-oxoglutarate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.nuclear_inventory import cell, nucleus


class Phf8Removal(Component):
    source = (
        "RHEA:60188, PMID 20208542. Resolve two oxidations. Borrow "
        "KDM3A 0.5/T scale at 1 U ketoacid. Assume common occupancy, "
        "equal limiting rates and plain me2 affinity for me1. Oxygen "
        "and Fe(II) buffered, rapid nuclear exchange as for KDM4A."
    )
    enzyme: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    k4: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    half = parameter((8 / 134) * U, within=(0.001, 1000))
    _l = linked / half
    _d = di / (1 * U)
    _m = mono / (1 * U)
    _scale = activity * enzyme * keto / (1 + _l + _d + _m)
    linked_loss = cycle(
        rate=_scale * _l,
        per_cycle=[spend(1, linked), form(1, k4), form(1, mono), move(1, keto, succinate),
                   form(1, gas), form(1, carbon)], publish_extent=True,
    )
    first = cycle(
        rate=_scale * _d,
        per_cycle=[move(1, di, mono), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    second = cycle(
        rate=_scale * _m,
        per_cycle=[move(1, mono, zero), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_phf8", U)
linked = cell.stock(nucleus, "linked_h3k4me3_k9me2", U)
me3 = cell.stock(nucleus, "h3k4_me3", U)
released = cell.stock(nucleus, "phf8_formaldehyde", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (enzyme, linked, me3, released)}
erase = Phf8Removal(
    enzyme=enzyme, linked=linked, k4=me3, di=me2, mono=me1, zero=k9_free,
    keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, carbon=released,
)
parts: tuple[Component, ...] = (
    erase, RemodelerAccess(pool=me1).named("h3k9_me1_access"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional active nuclear PHF8 cohort."),
    pt.degradation(enzyme, 0.25 / T, source="Borrow 4 T effective lifetime from KDM3A."),
)
