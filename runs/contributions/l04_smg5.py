"""PMID 23348841. Worm structure and human functional assays support
a 1:1 SMG5–SMG7 complex for efficient NMD. Allow free dimers to exchange
subunits. Keep l10_smg7 as sole source and sink of paired protein.
Count either monomer plus available and RNA-bound pairs, adjusted for
paired turnover. At equal initial SMG7 compare limiting versus matched
SMG5 in a dissociated pulse for SMG6 incision and POP2 handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_smg7 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurveillanceAssembly(Component):
    source = (
        "Assume association matches marked RNA capture at unit partner. "
        "Assume a stable pair with a 10 T dwell matching free turnover."
    )
    five: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    assemble = cycle(rate=association * five * seven,
                     per_cycle=[move(1, five, pair), spend(1, seven)], publish_extent=True)
    dissociate = cycle(rate=release * pair,
                       per_cycle=[move(1, pair, five), form(1, seven)])


five = cell.stock(cytosol, "free_smg5", U)
seven = cell.stock(cytosol, "free_smg7", U)
parts: tuple[Component, ...] = (SurveillanceAssembly(five=five, seven=seven, pair=dimer),)
start: dict[Stock, Quantity] = {five: 0 * U, seven: 0 * U}
