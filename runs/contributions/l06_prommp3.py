"""R-HSA-1592371. With fixed plasminogen compare partial and mature
MMP1 arrival across proMMP3 inputs. The same plasmin initiates both
routes and mature MMP3 can finish MMP1. Count one plasmin and one
MMP3 in the complex. First minus final fragments counts free
intermediate plus twice the paired stock from precursor-only input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_mmp3 import intermediate
from runs.contributions.l06_prommp1 import PlasminInitiation, plasmin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StromelysinInitiation(PlasminInitiation):
    source = (
        "PMIDs 2383557 and 2468156. Select extracellular plasmin "
        "from the reported alternatives. Pool the initially clipped "
        "forms before bimolecular processing. Borrow proMMP1 capture "
        "at 1/(U T) and 1/T cleavage. Buffer water."
    )


precursor, held, piece = states = tuple(
    cell.stock(cytosol, "extracellular_prommp3_" + label, U)
    for label in ("intact", "on_plasmin", "first_piece")
)
parts: tuple[Component, ...] = (
    StromelysinInitiation(enzyme=plasmin, precursor=precursor, held=held,
                           mature=intermediate, peptide=piece),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
