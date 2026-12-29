"""R-HSA-9766227 plasma membrane black box with three ubiquitins.

PMID 16980628 supports RING dependence and K48-linked CDH1 marking
in human cell assays. Keep MDM2 on the marked product as curated,
then model dissociation explicitly. Carry CTNNB1 through this short
pulse. Hold tagged pairs outside the mobile pool pending sorting.
Compare p120 occupancy and donor availability to FEM1A at fixed MDM2
export with transfer disabled. No specific E2 identity inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_mdm2_cdh1 import bound, mobile
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinTagging(Component):
    source = (
        "One shared precharged donor package per ubiquitin for this "
        "resolved chain. Activation upstream. Borrow FEM1A transfer "
        "hazard for each encounter and assume no intermediate escape. "
        "MDM2 remains active during this short pulse."
    )
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=activity * complexed * donor,
                per_cycle=[move(1, complexed, product), spend(1, donor)], publish_extent=True)


class CadherinRelease(Component):
    source = "Borrow the unmodified MDM2 complex two-T mean residence after completion."
    complexed: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    detach = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, pair), form(1, ligase)])


stages = tuple(cell.stock(cytosol, f"surface_mdm2_cdh1_ctnnb1_ub_{i}", U) for i in (1, 2, 3))
tagged = cell.stock(cytosol, "surface_k48_cdh1_ctnnb1", U)
steps = tuple(
    CadherinTagging(complexed=previous, donor=donor, product=product).named(f"cdh1_tag_{i}")
    for i, (previous, product) in enumerate(zip((bound, *stages[:2]), stages), 1)
)
release = CadherinRelease(complexed=stages[-1], ligase=mobile, pair=tagged)
parts: tuple[Component, ...] = (*steps, release, Access(pool=bound).named("mdm2_cdh1_access"))
# Each intermediate holds one MDM2. Count 1, 2, 3, 3 ubiquitins respectively.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, tagged)}
