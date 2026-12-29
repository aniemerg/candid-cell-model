"""Q13253. PMID 8752214 supports BMP4 receptor exclusion by
Noggin, PMID 12478285 provides the BMP7 complex structural analogy.
Assume one Noggin dimer masks one mature BMP2 or BMP4 dimer.
Compete with Gremlin and ALK3. Follow SMAD1 marking and ActRIIA
left for activin. No receptor inhibition outside occupied ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_crim1 import ligand
from runs.contributions.l06_sostdc1 import bmp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NogginCapture(SkaPairing):
    source = (
        "Borrow Gremlin unit encounter coefficient. Assume slow "
        "0.1/T release for both high-affinity interactions with no "
        "resolved ligand preference in this extracellular pulse."
    )


noggin, two, four = states = tuple(cell.stock(cytosol, name, U) for name in (
    "soluble_noggin_dimer", "noggin_bmp2", "noggin_bmp4",
))
parts: tuple[Component, ...] = (
    NogginCapture(first=noggin, second=bmp2, pair=two, off=0.1 / T).named("noggin_two"),
    NogginCapture(first=noggin, second=ligand, pair=four, off=0.1 / T).named("noggin_four"),
    Access(pool=noggin).named("soluble_noggin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
