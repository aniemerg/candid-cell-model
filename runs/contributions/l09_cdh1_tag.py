"""R-HSA-9766227 plasma membrane black box with three ubiquitins.

PMID 16980628 supports RING dependence and K48-linked CDH1 marking
in human cell assays. Keep MDM2 on the marked product as curated,
then move the intact complex to an early endosome before dissociation. Carry CTNNB1 through this short
pulse. Hold tagged pairs outside the mobile pool pending sorting.
Compare p120 occupancy and donor availability to FEM1A at fixed MDM2
export with transfer disabled. No specific E2 identity inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_serpinb13 import idle, loaded, gdp, phosphate_c
from runs.contributions.l09_spopl import client as eps15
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


class CadherinEntry(Component):
    source = (
        "R-HSA-9934584 and PMID 16980628 support EPS15 and dynamin-dependent "
        "co-transport. Assume rapidly exchanging EPS15 and DNM2-compatible "
        "dynamin. One effective dynamin-GTP unit per cargo pools scission "
        "and delivery. Borrow 1/T turnover at unit inputs from l09_serpinb13. "
        "Water buffered. Return GTPase for exchange and EPS15 for reuse."
    )
    surface: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    enter = cycle(
        rate=turnover * surface * adaptor * motor,
        per_cycle=[move(1, surface, delivered), move(1, motor, recycled),
                   form(1, released), form(1, phosphate)],
        publish_extent=True,
    )


class CadherinRelease(Component):
    source = "Borrow the unmodified MDM2 complex two-T mean residence after completion."
    complexed: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    detach = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, pair), form(1, ligase)])


stages = tuple(cell.stock(cytosol, f"surface_mdm2_cdh1_ctnnb1_ub_{i}", U) for i in (1, 2, 3))
arrived = cell.stock(cytosol, "early_endosome_mdm2_k48_cdh1_ctnnb1", U)
tagged = cell.stock(cytosol, "early_endosome_k48_cdh1_ctnnb1", U)
steps = tuple(
    CadherinTagging(complexed=previous, donor=donor, product=product).named(f"cdh1_tag_{i}")
    for i, (previous, product) in enumerate(zip((bound, *stages[:2]), stages), 1)
)
entry = CadherinEntry(surface=stages[-1], adaptor=eps15, motor=loaded, recycled=idle,
                      released=gdp, phosphate=phosphate_c, delivered=arrived)
release = CadherinRelease(complexed=arrived, ligase=mobile, pair=tagged)
parts: tuple[Component, ...] = (*steps, entry, release, Access(pool=bound).named("mdm2_cdh1_access"))
# Each intermediate holds one MDM2. Count 1, 2, 3, 3, 3 ubiquitins respectively.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, arrived, tagged)}
