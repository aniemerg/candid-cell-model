"""Vary LPCAT2 activity at fixed LPC, arachidonoyl-CoA and PNPLA6 inputs.

Follow the existing PNPLA6 route and cytosolic CoA release. Each new
phosphatidylcholine retains one tracked LPC and one acyl group.
Keep the ether-linked lyso-PAF cohort separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l12_pnpla6 import lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LPCAT2Transfer(Component):
    source = (
        "Q7L5N7 row 504468 (IDA, GO:0047184), RHEA:12937. PMC4280512 "
        "reviews arachidonoyl-CoA use by LPCAT2. Assume this donor can "
        "acylate the compatible ER 1-acyl LPC fraction represented here. "
        "Use the existing l06_scd5 allocation. At unit enzyme and donor "
        "assume 1/T conversion as for other ER transfer pulses."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * acceptor,
        per_cycle=[move(1, donor, released), move(1, acceptor, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_lpcat2", U)
arachidonoyl = cell.stock(cytosol, "arachidonoyl_coa", U)
pc = cell.stock(cytosol, "er_arachidonoyl_pc", U)
reaction = LPCAT2Transfer(enzyme=active, donor=arachidonoyl, acceptor=lpc, released=coa, product=pc)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced ER delivery at 1 U.")
loss = degradation(active, 0.05 / T, source="Illustrative 20 T lifetime, long relative to transfer.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, arachidonoyl: 0 * U, pc: 0 * U}
