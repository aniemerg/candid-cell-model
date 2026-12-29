"""KDM4D demethylation competes for unoccupied K9me3 and K9me2.

Q6B0I6 RHEA:60200. PMC3308871 human catalytic-domain peptide
kinetics favor K9me3 over me2, with apparent Km contributing strongly
for KDM4D. Do not extend the paralog KDM4A's K36 activity to KDM4D.
Stop at K9me1 over the pulse. The existing KDM3A route can continue.

Transfer 0.5 U from K9-free to K9me3, then compare equal HP1 at 0
and 0.5 U enzyme. Reader occupancy protects tails until release. The
intermediate can re-enter SETDB2, support the G9a reader or lose a
second methyl group. Each new formaldehyde counts one methyl loss
and one 2-oxoglutarate converted to succinate plus carbon dioxide.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_setdb2 import me3
from runs.nuclear_inventory import cell, nucleus


class Kdm4dRemoval(Component):
    source = (
        "PMC3308871. Assume twofold lower me3 half-scale than me2 to "
        "represent the observed preference, without transferring peptide "
        "rates to chromatin. Shared catalytic capacity and 0.5/T at 1 U "
        "ketoacid as for PHF8. Buffered oxygen, iron and rapid exchange."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    half_tri = parameter(0.5 * U, within=(0.001, 1000))
    half_di = parameter(1 * U, within=(0.001, 1000))
    _t = tri / half_tri
    _d = di / half_di
    _scale = activity * enzyme * keto / (1 + _t + _d)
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


enzyme = cell.stock(nucleus, "active_kdm4d", U)
released = cell.stock(nucleus, "kdm4d_formaldehyde", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, released: 0 * U}
erase = Kdm4dRemoval(
    enzyme=enzyme, tri=me3, di=me2, mono=me1, keto=carbon.keto,
    succinate=carbon.succinate, gas=carbon.gas, carbon=released,
)
parts: tuple[Component, ...] = (
    erase,
    pt.synthesis(enzyme, 0 * U / T, source="Optional mature nuclear KDM4D cohort."),
    pt.degradation(enzyme, 0.25 / T, source="Borrow KDM4A lifetime of 4 T."),
)
