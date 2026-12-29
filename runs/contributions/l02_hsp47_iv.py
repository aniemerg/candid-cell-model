"""R-HSA-2089971. HSP47-assisted export to the existing NC1 pools.

PMID 15282337 reports fourfold slower type IV secretion in mouse
Hsp47-null ES cells. This includes folding, so borrow only direction
for the protected loading step. Extend alpha112 behavior to 345 and
556 conditionally on chain availability. Retain unassisted export.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_col4a1, l02_col4a6, l03_collagen_iv
from runs.contributions.l02_hsp47 import TripleHelixSorting, active
from runs.contributions.l11_copii import free


class TypeIVSorting(TripleHelixSorting):
    source = __doc__ + " Assume type I rates and one HSP47 site per trimer."


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, cargo in (("112", l02_col4a1), ("345", l03_collagen_iv), ("556", l02_col4a6)):
    held = l03_collagen_iv.collagen("er_serpinh1_" + label)
    parts += (TypeIVSorting(free=active, folded=cargo.trimer, held=held,
                            coat=free, loaded=cargo.loaded).named("hsp47_iv_" + label),)
    start[held] = 0 * U
# Vary type I load at matched alpha112 and alpha556 inputs. Compare
# mixed NC1 arrival. Each held form counts one HSP47 plus the indicated
# three chains. Only loaded forms use coat.
