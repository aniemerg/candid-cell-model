"""Differentiating lens fiber pulse in place of preloaded BFSP1 tail.

Compare AQP0 occupancy and water distribution at fixed BFSP1 while
varying phakinin. Each assembled or processed repeat retains three
BFSP2 and the BFSP1 N-terminal material. Processing yields one
myristoylation-competent tail. No acylation or second tail input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_bfsp1 import fragment
from runs.contributions.l09_casp2 import Separation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LensAssembly(Component):
    source = (
        "PMC2290875 bovine lens immunoblot, approximate phakinin to "
        "filensin ratio 3:1. Transfer to human repeat equivalents. "
        "Assume stable assembly with 1/(U T) encounter in sets."
    )
    filensin: Stock = reads_amount(U)
    phakinin: Stock = reads_amount(U)
    repeat: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=rate * filensin * (phakinin / 3),
                  per_cycle=[move(1, filensin, repeat), spend(3, phakinin)])


class LensProcessing(Separation):
    source = (
        "PMC6713518 recombinant human BFSP1 cleavage by multiple "
        "caspases. Select cytosolic CASP2 as a conditional contributor "
        "distinct from nuclear CASP2. Assume postassembly access only "
        "and borrow 1/(U T) processing. Water buffered."
    )


one, two, repeat, remnant, enzyme = states = tuple(cell.stock(cytosol, name, U) for name in
    ("full_length_bfsp1", "free_bfsp2", "lens_beaded_repeat", "lens_repeat_without_tail",
     "lens_active_casp2"))
parts: tuple[Component, ...] = (
    LensAssembly(filensin=one, phakinin=two, repeat=repeat),
    LensProcessing(enzyme=enzyme, intact=repeat, amino=remnant, carboxyl=fragment),
    synthesis(enzyme, 0 * U / T, source="Optional lens processing pulse."),
    degradation(enzyme, 0.5 / T, source="Borrow CASP2 2 T active lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
