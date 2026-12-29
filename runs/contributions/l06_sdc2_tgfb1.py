"""In a fibroblast setting interpret the unoccupied SDC2 tail pool
as whole mobile surface cores. Vary SDC2 and follow mature dimer
return to decorin. Exclude LAP-bearing secretory cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_cilp import DiscRetention
from runs.contributions.l02_sdc2 import tail
from runs.contributions.l09_dcn_mmp7 import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanTwoLigand(DiscRetention):
    source = (
        "R-HSA-2731078 PMID 14976204 renal papillary fibroblasts, "
        "direct syndecan-2 ectodomain binding. Assume one mature "
        "dimer per exposed core and 1 T unit encounter and residence "
        "as in l02_cilp. Hold occupied receptor at surface. No change "
        "to receptor transcription or inference of signal gain."
    )


bound = cell.stock(cytosol, "sdc2_mature_tgfb1", U)
parts: tuple[Component, ...] = (SyndecanTwoLigand(core=tail, partner=ligand, bound=bound, off=1/T),)
start: dict[Stock, Quantity] = {bound: 0 * U}
