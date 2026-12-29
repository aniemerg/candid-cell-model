"""Route accessible H3K4me3 from PHF8 through KDM5C to me2, me1 and me0.

P41229 RHEA:60208. PMID 26645689 detected a transient dimethyl peak
in human enzyme peptide assays. Model distributive removal so the
intermediates are available to SAGA and PHIP and compete with KDM1A/B.
Represent the full three-step annotation with a weak last step, an
uncertain assumption. Methyl groups lost to other enzymes count toward
their own product balances. Only unlinked K4 is available here.

Move 1 U of K4me0 to me3 and compare 0 vs 0.5 U active KDM5C. Follow
the transient K4me2 signal and K9 acetylation at equal SAGA donor.
Each oxidation consumes one 2-oxoglutarate and forms a succinate, CO2
and formaldehyde. Use rapid nuclear exchange and buffered oxygen and
Fe(II) as in l07_kdm4a.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_kmt2a import me0, me1, me2
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class K4Stepdown(Component):
    source = (
        "PMID 26645689 KDM5C fragment, apparent Km 6 µM 2-oxoglutarate "
        "and 3.3 µM H3K4me3 peptide. At assumed 10 µM/U for each, use "
        "0.6 and 0.33 U. Extend the peptide midpoint to lower states. "
        "PMC10247153 shows nucleosome sensitivity to auxiliary domains. "
        "Borrow LSD2 0.5/T instead of peptide kcat in minutes. Assume "
        "tenfold slower last step as a sensitivity parameter."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    tail_half = parameter(0.33 * U, within=(0.001, 1000))
    keto_half = parameter(0.6 * U, within=(0.001, 1000))
    residual = parameter(0.1, within=(0, 1))
    _scale = turnover * enzyme * keto / (keto_half + keto) / (tail_half + tri + di + mono)
    first = cycle(
        rate=_scale * tri,
        per_cycle=[move(1, tri, di), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    second = cycle(
        rate=_scale * di,
        per_cycle=[move(1, di, mono), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    last = cycle(
        rate=residual * _scale * mono,
        per_cycle=[move(1, mono, zero), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_kdm5c", U)
released = cell.stock(nucleus, "kdm5c_formaldehyde", U)
start: dict[Stock, Quantity] = {active: 0 * U, released: 0 * U}
erase = K4Stepdown(
    enzyme=active, tri=me3, di=me2, mono=me1, zero=me0, keto=carbon.keto,
    succinate=carbon.succinate, gas=carbon.gas, carbon=released,
)
parts: tuple[Component, ...] = (
    erase,
    pt.synthesis(active, 0 * U / T, source="Optional mature nuclear KDM5C."),
    pt.degradation(active, 0.25 / T, source="Borrow PHF8 4 T mean lifetime."),
)
