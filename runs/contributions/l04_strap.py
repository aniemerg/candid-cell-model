"""Model STRAP as a determinant of cytosolic SMN availability.

Q9Y3F4 GO:0000387, GO:0032797 and cytosolic IDA 775918–20. Human
SMN association experiments (PMID 15848170) support UNRIP/STRAP on
assembly-competent complexes. Cellular redistribution (PMID 16159890)
motivates enhanced nuclear accumulation when STRAP is scarce. Do not
require STRAP for catalysis. Assume rapid binding equilibrium and a
closed STRAP reserve over this interval. No ATP use for redistribution
is resolved. The existing SMN assembly cycle owns its ATP debit.

Only free SMN shuttles. Preserve existing supply, loss and competition
with Sm loading. Borrow a 1 T unprotected departure time comparable to
loading, a 2 T return time and half protection at 0.25 U STRAP.
The PRMT5-prepared cohort now binds the shared free stock explicitly.
STRAP thus acts through availability without an extra rate multiplier.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_smn as assembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmnRetention(Component):
    source = "Q9Y3F4. STRAP slows departure without creating SMN or extra U1 particles."
    strap: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    departure = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    enter = flow(
        source=available, target=reserve,
        rate=departure * available * (0.25 * U) / (strap + 0.25 * U), publish_total=True,
    )
    return_to_cytosol = flow(source=reserve, target=available, rate=recycling * reserve)


strap = cell.stock(cytosol, "competent_strap", U)
reserve = cell.stock(nucleus, "shuttled_smn", U)
retention = SmnRetention(
    strap=strap, available=assembly.smn, reserve=reserve,
)
parts: tuple[Component, ...] = (retention,)
# All tracked SMN starts in l01_smn. One STRAP equivalent per starting slot.
start: dict[Stock, Quantity] = {strap: 0.25 * U, reserve: 0 * U}
