"""R-HSA-3785684. PMID 7075587 studied binding domains in
human plasma fibronectin fragments after cathepsin G cleavage.
Use the shared mobile FN pool as a plasma-derived cohort. Compare
intact substrate for TGM2 and MMP14 with or without extracellular
CTSG. No inference that all binding domains are destroyed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PlasmaFnCut(CollagenaseThree):
    source = (
        "Assume one processed CTSG held per mobile FN equivalent and "
        "one fragment set per equivalent released after cleavage. "
        "Use 1/(U T) association and 5 T residence from MMP14 on FN. "
        "Track only loss from intact crosslinking eligibility."
    )


active = cell.stock(cytosol, "pericellular_active_ctsg", U)
held = cell.stock(cytosol, "pericellular_ctsg_fn", U)
fragments = cell.stock(cytosol, "pericellular_ctsg_fn_fragment_sets", U)
parts: tuple[Component, ...] = (
    PlasmaFnCut(free=active, substrate=free, held=held, product=fragments),
    Access(pool=active).named("pericellular_ctsg_access"),
    synthesis(active, 0 * U / T, source="Optional mature extracellular enzyme input."),
    degradation(active, 0.05 / T, source="Borrow ELANE free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, held, fragments)}
