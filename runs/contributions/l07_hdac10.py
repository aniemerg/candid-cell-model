"""Recover cytosolic spermidine with an isomer-selective HDAC10.

R03 Q969S8 GO:0047611 EXP 596671, cytosol IDA 596701. Recombinant
human HDAC10 in PMID 28516954 showed weak acetyllysine activity and
kcat/Km of 2900 and 24 M^-1 s^-1 for N8- and N1-acetylspermidine.
Restrict this model to those substrates. No histone loss is inferred.
Use the ratio in the low-substrate limit with active metal-loaded HDAC10.
Assume one U enzyme gives N8 a 1 T mean lifetime. Water is buffered.

Compare equal small cytosolic pulses of either isomer with the same
vesicle transport capacity. Both reactions contribute to the ACY1
acetate pool and supply the shared VPAT substrate without consuming SAM.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l11_putrescine import spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolyamineRecovery(Component):
    source = "Q969S8 and doi:10.1038/ncomms15368. One acetate per hydrolysis."
    enzyme: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(24 / 2900, nonnegative=True)
    n8 = cycle(
        rate=activity * enzyme * preferred,
        per_cycle=[spend(1, preferred), form(1, recovered), form(1, released)],
        publish_extent=True,
    )
    n1 = cycle(
        rate=relative * activity * enzyme * alternative,
        per_cycle=[spend(1, alternative), form(1, recovered), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_hdac10", U)
n8 = cell.stock(cytosol, "n8_acetylspermidine", U)
n1 = cell.stock(cytosol, "n1_acetylspermidine", U)
start: dict[Stock, Quantity] = {active: 1 * U, n8: 0 * U, n1: 0 * U}
recovery = PolyamineRecovery(
    enzyme=active, preferred=n8, alternative=n1, recovered=spermidine, released=acetate,
)
parts: tuple[Component, ...] = (
    synthesis(active, 0.1 * U / T, source="Assume steady supply at 1 U loaded enzyme."),
    degradation(active, 0.1 / T, source="Borrow the 10 T SIN3B turnover scale."), recovery,
)
