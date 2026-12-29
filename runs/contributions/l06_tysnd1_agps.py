"""Compare ACAA1 maturation and ether formation at matched PEX7
import with different AGPS input. Each occupied protease holds one
AGPS chain and releases one targeting peptide per processing event.
The existing PTS2 machinery still owns all receptor recycling.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_tysnd1 import MatrixProcessing, active, peroxisome
from runs.contributions.l11_agps import imported, active as synthase
from runs.nuclear_inventory import cell


class AgpsProcessing(MatrixProcessing):
    source = (
        "Reactome 99 R-HSA-9033506, PMID 23459139 mouse PTS2 studies "
        "support TYSND1-dependent AGPS maturation/localization. Assume "
        "postimport cleavage and rapid FAD loading before access to "
        "palmitoyl-DHAP. Competence of unprocessed enzyme is unresolved. "
        "Borrow ACAA1 1/(U T) association and 1/T cleavage. Buffer water."
    )


held = cell.stock(peroxisome, "tysnd1_pro_agps", U)
peptide = cell.stock(peroxisome, "released_agps_pts2", U)
parts: tuple[Component, ...] = (
    AgpsProcessing(enzyme=active, precursor=imported, held=held, mature=synthase, peptide=peptide),
)
start: dict[Stock, Quantity] = {held: 0 * U, peptide: 0 * U}
