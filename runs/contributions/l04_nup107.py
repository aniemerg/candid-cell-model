"""PMC2150808. HeLa co-precipitation recovers NUP107, NUP133 and
NUP96. Model the direct NUP107:NUP133 pair first and subsequent
incorporation of processed NUP96 in the mobile cytosolic Y cohort.
Assembly order is assumed. No separate NUP98 precursor counted.

At matched NUP133, NUP96 and arm pulses vary NUP107 for downstream
SEC13 recruitment. Count free NUP107 plus pair plus stem plus cumulative
stem incorporation. Borrow stable 1:1 joins at 1/(U T) from l08_nup37.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_nup37 import YSubassembly, stem
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


nup107, nup133, nup96, pair = (
    cell.stock(cytosol, name, U) for name in
    ("free_nup107", "free_nup133", "mature_nup96", "nup107_nup133")
)
parts: tuple[Component, ...] = (
    YSubassembly(left=nup107, right=nup133, product=pair).named("nup107_pair"),
    YSubassembly(left=pair, right=nup96, product=stem).named("nup107_stem"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nup107, nup133, nup96, pair)}
