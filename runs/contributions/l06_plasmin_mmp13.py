"""R-HSA-1602488. PMID 8663255 supports two opposed plasmin effects
on purified human protein. The reported cellular activation relied on
other enzymes. Require an explicit accessible extracellular plasmin
context. Compare collagen II use with and without the second cut.
Count both complexes in plasmin and MMP13 totals. The shortened
chain retains the core but no longer contributes to collagen cutting.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_mmp13 import Maturation, active, precursor
from runs.contributions.l06_prommp1 import PlasminInitiation, plasmin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlasminProcessing(PlasminInitiation):
    source = (
        "PMID 8663255. Select plasmin, collapse propeptide cleavages "
        "before autocleavage to one fragment set. Allow separate loss "
        "of the C-terminal domain on any accessible mature MMP13. "
        "Match 1/T cleavage to proMMP1. Both association constants "
        "default off pending co-accessibility, use 1/(U T) each for "
        "an illustrative exposed cohort. Buffer water."
    )


held, intermediate, first, final, late, core, tail = states = tuple(
    cell.stock(cytosol, "extracellular_mmp13_by_plasmin_" + label, U)
    for label in ("bound", "intermediate", "first_set", "final_piece", "bound_active",
                  "short_chain", "tail")
)
initiate = PlasminProcessing(enzyme=plasmin, precursor=precursor, held=held,
                             mature=intermediate, peptide=first, binding=0 / (U * T))
truncate = PlasminProcessing(enzyme=plasmin, precursor=active, held=late,
                             mature=core, peptide=tail, binding=0 / (U * T))
parts: tuple[Component, ...] = (
    initiate.named("plasmin_prommp13"),
    Maturation(precursor=intermediate, product=active, piece=final).named("mmp13_after_plasmin"),
    truncate.named("plasmin_mmp13_truncation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
