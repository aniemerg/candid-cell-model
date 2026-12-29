"""P07585 PMID 23798385. Soluble decorin core binding to KDR
ectodomain (apparent Kd about 2 nM) was displaced by VEGFA.
Assume exposed core on mobile extracellular decorin in a permissive
endothelial patch. Limit to competition for one receptor unit before
VEGFA capture. No inference of ligand-independent kinase quiescence,
PEG3 induction or whole-cell motility from occupancy.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dcn import dcn, ProteoglycanRetention
from runs.contributions.l10_esm1 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecorinKdr(ProteoglycanRetention):
    source = (
        "Borrow endorepellin 1/(U T) encounter and 4 T surface "
        "residence. Soluble core affinity does not calibrate a "
        "membrane U or binding of the intact proteoglycan."
    )


held = cell.stock(cytosol, "decorin_vegfr2", U)
parts: tuple[Component, ...] = (DecorinKdr(core=dcn, partner=surface, bound=held),)
# Compare VEGFA165-dependent KDR marking after ESM1 release across
# decorin inputs. Held contains one KDR unit and one decorin core,
# inaccessible to matrix retention or LRP1 uptake until release.
start: dict[Stock, Quantity] = {held: 0 * U}
