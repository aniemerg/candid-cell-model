"""Reactome R-HSA-9969540 after R-HSA-9969519. Resolve DNAL1
(NCBI Gene 83544) and outer-arm specific DNAL4 (PMC8754002) as
separate requirements. Supply each in full arm equivalents. Remaining
DYNLT2, roadblock and NME8 requirements are one matched set, leaving
copy numbers and DYNLRB isoform unresolved. Exclude light chains
already committed to I1/f. No exchange once packaged.

Compare both DNAAF9 packaging extents under limiting DNAL1. Each
complete arm transfers one heavy/intermediate core plus one of each
light equivalent. Unfinished cores still retain DNAH5 and DNAI1:DNAI2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l12_dnah11 as proximal, l12_shulin as distal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OuterLights(Component):
    source = __doc__
    first: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    near: Stock = reads_amount(U)
    far: Stock = reads_amount(U)
    proximal: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    # Assume equal access for both forms. Lump sequential recruitment
    # at low occupancy into a 1/T hazard at unit pools like I1/f.
    limit = parameter(2 / T, nonnegative=True)
    first_access = share(first, capacity=limit * first, grant=proportional)
    fourth_access = share(fourth, capacity=limit * fourth, grant=proportional)
    set_access = share(other, capacity=limit * other, grant=proportional)
    completion = parameter(1 / (U * U * U * T), nonnegative=True)
    _rate = completion * first * fourth * other
    type_one = cycle(rate=_rate * near, publish_extent=True,
                     per_cycle=[move(1, near, proximal), spend(1, first), spend(1, fourth), spend(1, other)])
    type_two = cycle(rate=_rate * far, publish_extent=True,
                     per_cycle=[move(1, far, distal), spend(1, first), spend(1, fourth), spend(1, other)])


dnal1, dnal4, rest = (
    cell.stock(cytosol, name, U) for name in (
        "oda_dnal1_equivalents", "oda_dnal4_equivalents", "oda_remaining_light_chain_set",
    )
)
parts: tuple[Component, ...] = (
    OuterLights(first=dnal1, fourth=dnal4, other=rest, near=proximal.core, far=distal.core,
                proximal=proximal.arm, distal=distal.arm),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dnal1, dnal4, rest)}
