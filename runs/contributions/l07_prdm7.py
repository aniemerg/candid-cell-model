"""PRDM7 completes a K4 methylation cycle with KDM5C.

Q9NQW5 RHEA:60272. PMID 27129774 Table 1 reports human PRDM7
turnover on H3 peptides of 9, 8 and 190 per hour for me0, me1 and
me2 respectively. Use ratios only. Approximate the reported fivefold
advantage in catalytic efficiency on me2 by the relative midpoints
below. No K36 arm or germ-cell-specific activity assumed.

At fixed KMT2A and SAM compare 0 and 0.5 U active PRDM7. The last
step removes me2 from SAGA recognition and supplies the independent
K4me3 substrate of KDM5C. It does not create an inferred K9 linkage.
Each step conserves one K4 position, spends one SAM and produces one
SAH. Gross donor expenditure can continue without net accumulation
of methyl equivalents during concurrent KDM5C activity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_kmt2a import me0, me1, me2, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class PrdmTransfer(Component):
    source = (
        "Q9NQW5, PMID 27129774. SAM Km 900 µM on me2 and me0 peptide "
        "Km 0.8 µM map to 9 U donor and 0.08 U sites at illustrative "
        "100 and 10 µM per U respectively. Extend the donor scale to all "
        "steps. Infer me1 and me2 midpoints from relative efficiencies. "
        "Assume 0.5/T maximal trimethylation to match KDM5C timescale."
    )
    enzyme: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capacity = parameter(0.5 / T, nonnegative=True)
    donor_half = parameter(9 * U, within=(0.001, 1000))
    zero_half = parameter(0.08 * U, within=(0.001, 1000))
    _z = zero / zero_half
    _m = mono / (zero_half * (8 / 9))
    _d = di / (zero_half * (190 / 45))
    _common = capacity * enzyme * donor / (donor_half + donor) / (1 + _z + _m + _d)
    first = cycle(
        rate=_common * _z * (9 / 190),
        per_cycle=[move(1, zero, mono), move(1, donor, spent)], publish_extent=True,
    )
    second = cycle(
        rate=_common * _m * (8 / 190),
        per_cycle=[move(1, mono, di), move(1, donor, spent)], publish_extent=True,
    )
    third = cycle(
        rate=_common * _d,
        per_cycle=[move(1, di, tri), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_prdm7", U)
start: dict[Stock, Quantity] = {active: 0 * U}
writer = PrdmTransfer(enzyme=active, zero=me0, mono=me1, di=me2, tri=me3, donor=sam, spent=sah)
parts: tuple[Component, ...] = (
    writer, RemodelerAccess(pool=me0).named("h3k4_me0_access"),
    pt.synthesis(active, 0 * U / T, source="Optional nuclear PRDM7 assembly."),
    pt.degradation(active, 0.05 / T, source="Borrow KMT2A effective 20 T lifetime."),
)
