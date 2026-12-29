"""R-HSA-3828025. PMID 19571574 demonstrates decorin cleavage
by MT1-MMP in vitro in a corneal study. Follow the named enzyme
MMP14. The supplied TMPRSS6 annotation is not supported by that
experiment. Compare surface dimer availability and free decorin
for TGF-beta retention at fixed active MMP14 input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dcn import dcn
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l02_mmp14 import monomer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecorinSurfaceCut(CollagenaseThree):
    source = (
        "Assume a single exposed active MMP14 can process soluble "
        "decorin before enzyme dimerization. Match the surface collagen "
        "route with 1/(U T) capture and 0.2/T completion. Count the "
        "whole fragment set once per original proteoglycan. Leave "
        "decorin complexes protected until their normal release."
    )


held = cell.stock(cytosol, "surface_mmp14_held_dcn", U)
fragments = cell.stock(cytosol, "matrix_mmp14_dcn_fragment_sets", U)
parts: tuple[Component, ...] = (
    DecorinSurfaceCut(free=monomer, substrate=dcn, held=held, product=fragments),
)
# Add held to MMP14 and decorin totals, fragments to decorin alone.
start: dict[Stock, Quantity] = {held: 0 * U, fragments: 0 * U}
