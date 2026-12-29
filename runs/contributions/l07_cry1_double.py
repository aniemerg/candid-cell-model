"""R-HSA-9859659. Resolve doubly phosphorylated CRY1 recognition.

PMID 19833968 mammalian AMPK studies support S71 and S280 involvement
in CRY1 instability. Assume the existing one-transfer pulse corresponds
to S71 and AMPK can add S280 before ligase capture. Site order and
the second site's direct kinase assignment are provisional. Keep
single-phosphate recognition. Do not infer further affinity gain.

The second ATP transfer diverts free primed CRY1 from immediate FBXL21
or FBXL3 capture. Resolve the FBXL3 option for this doubly marked
cohort. Count one ligase in each occupied complex. Donor-dependent
release returns SCF and enters the common tagged CRY1 pool, where
phosphate multiplicity is unresolved. Compare equal AMPK pulses at
fixed donor for competing FBXL3 availability to CRY2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_fbxl3 as fb
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CrySecondSite(fb.CryPriming):
    source = "Borrow first encounter 1/(U² T) at rapid nuclear ATP exchange. One ATP for the second mark."


double = cell.stock(nucleus, "cry1_s71p_s280p", U)
bound = cell.stock(nucleus, "scf_fbxl3_cry1_s71p_s280p", U)
parts: tuple[Component, ...] = (
    CrySecondSite(kinase=fb.ampk, substrate=fb.primed, primed=double, atp=fb.atp_c, adp=fb.adp_c),
    fb.CryRecognition(ligase=fb.active, client=double, bound=bound,
                      package=fb.nuclear_donor, tagged=fb.tagged).named("fbxl3_cry1_double"),
    Access(pool=bound).named("fbxl3_cry1_double_access"),
)
start: dict[Stock, Quantity] = {double: 0 * U, bound: 0 * U}
