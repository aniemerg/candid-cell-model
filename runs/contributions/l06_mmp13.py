"""R-HSA-1604732, PMID 8663255 and 8576151. Follow the 56 kDa
intermediate to active 48 kDa collagenase after MMP14 capture.
Restrict to the endostatin-free extracellular context. Compare
type II loss with and without surface MMP14 at equal precursor.
Each occupied state counts one MMP14 and one MMP13 chain. First
minus final fragment counts intermediates for precursor-only inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp13 import active
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l06_mmp1 import AutoProcessing
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InitialProcessing(MatrixProcessing):
    source = (
        "PMID 8663255. Assume free surface MMP14 monomer sufficient "
        "for first cut and match unit MMP14 docking and 1 T processing "
        "in the MMP2 route. No requirement for the TIMP2 scaffold."
    )


class Maturation(AutoProcessing):
    source = (
        "Reactome R-HSA-1604732. Assume effective first order "
        "autocleavage of exposed intermediate as for MMP1, 1/T. "
        "No assignment of intra- versus intermolecular cleavage. "
        "Water and catalytic metals buffered."
    )


precursor, held, intermediate, first, final = states = tuple(
    cell.stock(cytosol, "extracellular_mmp13_" + label, U)
    for label in ("precursor", "on_mmp14", "56kda", "first_piece", "final_piece")
)
parts: tuple[Component, ...] = (
    InitialProcessing(enzyme=monomer, precursor=precursor, held=held, mature=intermediate,
                      peptide=first, turnover=1 / T),
    Maturation(precursor=intermediate, product=active, piece=final),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
