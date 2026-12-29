"""Optional cytosolic MeCbl cohort with known upper ligand.

Q9Y4U1, RHEA:40719. PMID 19801555 measured apparent GSH Km
27.7 ± 3.9 µM with MeCbl aerobically. Borrow the saturable dependence
only. Stop at carrier-bound cob(I)alamin before oxidation and routing.
Each methyl group moves to one glutathione. Buffer protons. No free
MMACHC returns at chemistry, so generic ABCD4 cargo can lose capture
capacity. Do not assume that untyped CD320 cargo is methylcobalamin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l09_abcd4 import acceptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethylCobalaminProcessing(Component):
    source = (
        "Borrow ABCD4 capture and dissociation rates for MeCbl. Set "
        "GSH half scale to 1 U without a volume conversion. Assume "
        "chemistry matches dissociation at half saturation. Count "
        "enzyme once in the binary complex. Free turnover in l09_abcd4."
    )
    free: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    thioether: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=encounter * free * vitamin,
                    per_cycle=[move(1, free, bound), spend(1, vitamin)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, free), form(1, vitamin)])
    process = cycle(rate=turnover * bound * thiol / (half + thiol),
                    per_cycle=[move(1, bound, processed), move(1, thiol, thioether)],
                    publish_extent=True)


methyl = cell.stock(cytosol, "methylcobalamin", U)
loaded = cell.stock(cytosol, "mmachc_methylcobalamin", U)
processed = cell.stock(cytosol, "mmachc_cob_i_alamin", U)
product = cell.stock(cytosol, "s_methylglutathione", U)
parts: tuple[Component, ...] = (
    MethylCobalaminProcessing(free=acceptor, vitamin=methyl, bound=loaded, thiol=gsh,
                              processed=processed, thioether=product),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (methyl, loaded, processed, product)}
