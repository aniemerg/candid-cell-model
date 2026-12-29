"""Vary soluble GREM1 at fixed CRIM1 and pro-BMP4 input.
Follow receptor occupancy and SMAD1 marking with and without BMP2.
Each trapped state holds one ligand dimer and one GREM1 binding unit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_crim1 import ligand
from runs.contributions.l06_sostdc1 import bmp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GremlinCapture(SkaPairing):
    source = (
        "P12644 PMID 17522159 mouse metanephric mesenchyme BMP4 "
        "antagonism during ureteric bud outgrowth. PMID 25378054 SPR "
        "and renal-cell SMAD readouts support soluble GREM1 binding "
        "BMP2 more tightly than BMP4. Assume one neutralizing site "
        "per ligand and equal encounter 1/(U T) as for BMP4 receptor "
        "binding. Illustrate rank with 0.5/T vs 1/T escape, without "
        "inferring measured ratio or morphology. Optional local pulse."
    )


trap, four, two = (cell.stock(cytosol, name, U) for name in (
    "soluble_grem1", "grem1_bmp4", "grem1_bmp2"))
parts: tuple[Component, ...] = (
    GremlinCapture(first=trap, second=ligand, pair=four, off=1 / T).named("grem1_capture_bmp4"),
    GremlinCapture(first=trap, second=bmp2, pair=two).named("grem1_capture_bmp2"),
    Access(pool=trap).named("soluble_grem1_access"),
    Access(pool=ligand).named("outside_bmp4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trap, four, two)}
