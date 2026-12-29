"""Reactome R-HSA-3149563, PMID 18385497, PMID 22156578.
Select mitochondrial targeting by MMADHC. Lump unresolved crossing
and matrix capture into one delivery to an available MMAB site.
Do not assign pore activity to either cytosolic partner. Start with
typed MTRR-derived cob(II)alamin, excluding untyped ABCD4 cargo and
MMACHC-bound cob(I)alamin. No oxidation state change in transit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mmaa import receiver, occupied
from runs.contributions.l06_aqua_b12 import cob
from runs.contributions.l09_abcd4 import acceptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CobalaminTargeting(Component):
    source = (
        "Assume MMACHC capture of accessible cob(II)alamin at the "
        "apo-MTR encounter scale, one MMADHC per complex and 1 T "
        "transfer at unit MMAB. Recycle both factors upon delivery."
    )
    vitamin: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * chaperone * vitamin,
                    per_cycle=[move(1, chaperone, loaded), spend(1, vitamin)])
    target = cycle(rate=encounter * loaded * factor,
                   per_cycle=[move(1, loaded, paired), spend(1, factor)])
    deliver = cycle(rate=encounter * paired * acceptor,
                    per_cycle=[move(1, acceptor, delivered), move(1, paired, chaperone),
                               form(1, factor)], publish_extent=True)


factor = cell.stock(cytosol, "mitochondria_directed_mmadhc", U)
loaded = cell.stock(cytosol, "mmachc_cobii", U)
paired = cell.stock(cytosol, "mmachc_cobii_mmadhc", U)
parts: tuple[Component, ...] = (
    CobalaminTargeting(vitamin=cob, chaperone=acceptor, loaded=loaded, factor=factor,
                       paired=paired, acceptor=receiver, delivered=occupied),
    Access(pool=cob).named("cytosolic_cobii_access"),
    Access(pool=receiver).named("available_mmab_access"),
    Access(pool=factor).named("free_mmadhc_access"),
    synthesis(factor, 0.025 * U / T, source="Borrow MMACHC basal free supply."),
    degradation(factor, 0.1 / T, source="Borrow free MMACHC lifetime."),
)
# At equal vitamin compare MTR loading and MMAA offloading. Subtract
# repair-derived MMAB occupancy when counting imported cofactor.
start: dict[Stock, Quantity] = {factor: 0.25 * U, loaded: 0 * U, paired: 0 * U}
