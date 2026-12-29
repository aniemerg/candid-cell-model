"""O15079, PMID 10707983. Syntaxin-1 competition in neuronal
SNARE assembly. Use only terminal-accessible syntaphilin, excluding
mitochondrial anchors. Compare SNAP25 use, amisyn capture and
productive vesicle delivery as SNPH varies at fixed STX1A.
Each clamped state holds one syntaxin and no SNAP25 or vesicle.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_zdhhc17 import syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyntaxinClamp(SkaPairing):
    source = (
        "Assume one STX1A per SNPH site, kinetic parity with the "
        "amisyn encounter at 1/(U T) and 2 T residence. Stable sites "
        "during terminal pulse. Release precedes productive assembly."
    )


free = cell.stock(cytosol, "terminal_snph", U)
bound = cell.stock(cytosol, "terminal_snph_stx1a", U)
parts: tuple[Component, ...] = (SyntaxinClamp(first=free, second=syntaxin, pair=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
