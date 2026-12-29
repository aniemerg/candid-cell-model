"""R-HSA-9944092. Finite HDAC capacity of CHD4-containing NuRD.

PMID 9885572 and doi:10.7554/eLife.57663 Table 1. Minimal NuRD on
100 nM acetylated nucleosomes at 37 C has low normalized activity
(about 0.007/min). Transfer only substrate scope from the HDAC1
preparation to HDAC1/2-compatible cores. Assume equal K9 and K27
efficiency, no minutes-to-T conversion. Model the two HDACs together
with the original 0.4/(U T) dilute K27 slope per assembled unit.
Assume half saturation at 4 U combined sites, the inventory of one
position. Marks compete without requiring co-occurrence on one tail.

At equal assembled motor and K27ac, higher K9ac reduces K27 turnover
while reducing BRD4 recruitment to K9. One site recovered per acetate
released. Assume rapid exchange to cytosolic acetate used by ACY1.
No ATP cost for hydrolysis, independent of the existing remodeling step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l07_saga import k9_ac, k9_free
from runs.nuclear_inventory import acetylated, unmarked


class NurdHydrolysis(Component):
    source = "R-HSA-9944092. Competing acetyl sites at a common effective HDAC module."
    enzyme: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    cleared9: Stock = reads_amount(U)
    twentyseven: Stock = reads_amount(U)
    cleared27: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    slope = parameter(0.4 / (U * T), nonnegative=True)
    half = parameter(4 * U, within=(0.0001, 1000))
    k9 = cycle(rate=slope * enzyme * nine * half / (half + nine + twentyseven),
               per_cycle=[move(1, nine, cleared9), form(1, product)], publish_extent=True)
    k27 = cycle(rate=slope * enzyme * twentyseven * half / (half + nine + twentyseven),
                per_cycle=[move(1, twentyseven, cleared27), form(1, product)], publish_extent=True)


def hydrolysis(stock: Stock) -> Component:
    return NurdHydrolysis(enzyme=stock, nine=k9_ac, cleared9=k9_free, twentyseven=acetylated,
                          cleared27=unmarked, product=acetate).named("erase_" + stock.key.replace(".", "_"))


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
