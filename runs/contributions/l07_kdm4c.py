"""KDM4C supplies the linked dimethyl substrate read by PHF8 and KDM7A.

Q9H3R0 RHEA:60200, PMID 26747609 Table 1 and Fig 3A. Full-length
KDM4C peptide assays report ninefold enhancement of K9me3 catalytic
efficiency and 24-fold for K9me2 when K4me3 is on the same substrate.
Borrow ratios for a nuclear tail cohort. Use only the direction of
the mononucleosome effect. A separate K4 signal cannot stimulate a
different tail. Limit this comparison to K9-accessible enzyme.

Move 0.5 U each from K4me0 and free K9 into linked_tri. Compare the
same marks on separate tails using independent K4me3 and K9me3 stocks.
Track PHF8-linked removal and KDM7A occupancy. Count linked_tri and
l07_phf8.linked once in each position balance. After the second step
K4me3 and K9me1 are accounted for independently. Each step costs
one 2-oxoglutarate. Oxygen and Fe(II) buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon, l07_phf8 as k4
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_setdb2 import me3
from runs.nuclear_inventory import cell, nucleus


class CisDemethylation(Component):
    source = (
        "PMC4813556. Approximate enhancement by encounter weights only. "
        "Assume threefold baseline preference for tri over di substrate "
        "and the KDM4D effective 0.5/T ceiling at unit ketoacid. "
        "All four substrates draw on one catalytic capacity."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    both_tri: Stock = reads_amount(U)
    both_di: Stock = reads_amount(U)
    k4tri: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    tri_gain = parameter(9, nonnegative=True)
    di_gain = parameter(24, nonnegative=True)
    _t = tri / (1 * U)
    _d = di / (3 * U)
    _ct = tri_gain * both_tri / (1 * U)
    _cd = di_gain * both_di / (3 * U)
    _scale = activity * enzyme * keto / (1 + _t + _d + _ct + _cd)
    first = cycle(
        rate=_scale * _t,
        per_cycle=[move(1, tri, di), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    second = cycle(
        rate=_scale * _d,
        per_cycle=[move(1, di, mono), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    linked_first = cycle(
        rate=_scale * _ct,
        per_cycle=[move(1, both_tri, both_di), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    linked_second = cycle(
        rate=_scale * _cd,
        per_cycle=[spend(1, both_di), form(1, k4tri), form(1, mono),
                   move(1, keto, succinate), form(1, gas), form(1, carbon)], publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_kdm4c", U)
linked_tri = cell.stock(nucleus, "linked_h3k4me3_k9me3", U)
released = cell.stock(nucleus, "kdm4c_formaldehyde", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, linked_tri: 0 * U, released: 0 * U}
erase = CisDemethylation(
    enzyme=enzyme, tri=me3, di=me2, mono=me1, both_tri=linked_tri, both_di=k4.linked,
    k4tri=k4.me3, keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, carbon=released,
)
parts: tuple[Component, ...] = (
    erase,
    pt.synthesis(enzyme, 0 * U / T, source="Optional full-length nuclear KDM4C cohort."),
    pt.degradation(enzyme, 0.25 / T, source="Borrow KDM4D effective 4 T lifetime."),
)
