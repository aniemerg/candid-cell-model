"""O14576, human dynein reconstitution PMC3529016. Select the
DYNC1I1-only intermediate chain cohort. Substitute free chains and
light dimers for l12_dync1h1.partners. Compare nuclear pore docking
and BICD2 transport with equal heavy chains and varying DYNC1I1.
Each completed set and downstream motor holds two ICs and one of
each light dimer. Keep the ciliary light-chain allotments separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l12_dync1h1 import partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntermediateChainSet(Component):
    source = (
        "Assume a Tctex dimer bridges two intermediate chains before "
        "Roadblock and LC8 complete the assembly. This order and stable "
        "intermediate are illustrative. Match heavy chain 1 T encounter "
        "at unit partners with symmetry factor for identical ICs."
    )
    chain: Stock = reads_amount(U)
    tctex: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    roadblock: Stock = reads_amount(U)
    lc8: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=rate * chain * chain * tctex / 2,
                 per_cycle=[spend(2, chain), move(1, tctex, paired)])
    finish = cycle(rate=rate * paired * roadblock * lc8,
                   per_cycle=[move(1, paired, complete), spend(1, roadblock), spend(1, lc8)],
                   publish_extent=True)


chain, tctex, paired, roadblock, lc8 = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_dync1i1", "dynein1_tctex_dimer", "paired_dync1i1_tctex",
        "dynein1_roadblock_dimer", "dynein1_lc8_dimer",
    )
)
parts: tuple[Component, ...] = (
    IntermediateChainSet(chain=chain, tctex=tctex, paired=paired,
                         roadblock=roadblock, lc8=lc8, complete=partners),
    # l01_rab6b_dynlrb1 takes the same dimers onto Rab6B carriers.
    Access(pool=roadblock).named("dynein1_roadblock_dimer_access"),
    # The Tctex and LC8 dimers now have more than one drawer each, so the
    # policies that were missing are added here with their declarations:
    # l02_txndc17 cycles LC8 through its disulfide state, and the DYNC1I2
    # cohort of l12b_dync1i2 takes one dimer of each light chain per set.
    Access(pool=tctex).named("dynein1_tctex_dimer_access"),
    Access(pool=lc8).named("dynein1_lc8_dimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
