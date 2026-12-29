"""Two distinct mannosidases release the final GlcNAc for existing export.

R03 Q9Y2E5 GO:0004559 and GO:0043202. Human MAN2B2, UniProt Q9Y2E5
(PMID 16115860), acts on the alpha1,6 branch of Man2GlcNAc but excludes
the intact chitobiose core. Select that trisaccharide, leaving the
alpha1,3 branch and upstream trimming outside this pulse. Human lysosomal
beta-mannosidase completes disaccharide digestion (Essentials of Glycobiology,
https://www.ncbi.nlm.nih.gov/books/NBK1934/).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import lumen
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MannoseRelease(Component):
    source = (
        "One hydrolytic cut releases one mannose. Assume permissive pH, "
        "water and cofactors. Borrow Hex B low-load scaling (1 U/T at unit "
        "inputs). The MAN2B2 assay at pH 4 and 37 C reports specific "
        "activity per mg, which cannot calibrate arbitrary U and T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=efficiency * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, residual), form(1, mannose)],
        publish_extent=True,
    )


alpha = cell.stock(lysosome, "active_man2b2", U)
beta = cell.stock(lysosome, "active_manba", U)
core = cell.stock(lysosome, "alpha16_man2glcnac", U)
pair = cell.stock(lysosome, "beta14_manglcnac", U)
mannose = cell.stock(lysosome, "released_mannose", U)
first = MannoseRelease(enzyme=alpha, substrate=core, residual=pair, mannose=mannose).named("man2b2")
last = MannoseRelease(enzyme=beta, substrate=pair, residual=lumen, mannose=mannose).named("manba")
parts: tuple[Component, ...] = (
    first, last,
    *(synthesis(s, 0.1 * U / T, source="Assume delivery replacing loss at 1 U.")
      for s in (alpha, beta)),
    *(degradation(s, 0.1 / T, source="Borrow Hex B mean lifetime 10 T.") for s in (alpha, beta)),
)
# Optional core pulse. Twice core plus pair plus released mannose stays
# constant. Each last.cut supplies one sugar to shared export and NAGK.
start: dict[Stock, Quantity] = {
    alpha: 1 * U, beta: 1 * U, core: 0 * U, pair: 0 * U, mannose: 0 * U,
}
