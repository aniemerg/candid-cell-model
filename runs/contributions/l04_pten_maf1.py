"""MAF1 binds the PTEN promoter and raises induced PTEN message.

Reactome R-HSA-8944420 (release 99, nucleoplasm): MAF1 binds the
PTEN gene promoter. Li et al. 2016 (Hepatology 63:1928, PMID
26910647), human liver cancer cells and models: lowering MAF1
lowers PTEN expression and activates AKT-mTOR signalling, and MAF1
binds the PTEN promoter, enhancing its acetylation and activity. No
occupancy, fold change or rate is in the abstract.

Already present. Active nuclear MAF1 (l04_maf1) only sequestered
idle Pol III. PTEN has one gene arm, the p53 element of
l07_pten_p53, whose induced message is translated into the new
PTEN of l06_mir137 that FRK, STUB1 and the PTEN deubiquitinase use.

Model. MAF1 binds a supplied MAF1-responsive PTEN promoter
equivalent, 0.001 U as for the p53 element, at the open-chromatin
scale. The occupied element takes the l04_mnt Pol II share and
writes the existing induced PTEN message, so its one decay and one
translation serve both arms and no second source of PTEN is added.

What changes. MAF1 was a fixed active cohort, so PTEN now follows
it: more active MAF1 means more induced message and new PTEN. Each
occupied element also withdraws one MAF1 from Pol III, at promoter
scale a small relief of idle Pol III. Sum the vacant and bound
element and add the bound form to MAF1 totals.

Assumed. One MAF1 per element, 1/(U T) encounter and 2 T residence.
The acetylation the paper reports is not written as a separate
mark: its writer is not named in the abstract, so the effect is
inside the template share. mTOR-dependent MAF1 phosphorylation and
localisation stay implicit in the active cohort, as in l04_maf1.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_pten_p53 as pten, transcription as tx
from runs.contributions.l04_maf1 import free as maf1
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.nuclear_inventory import cell, nucleus


class Maf1Element(PromoterBinding):
    source = (
        "R-HSA-8944420; PMID 26910647: MAF1 binds the PTEN promoter. "
        "Borrow the open-dependent 1/(U T) encounter and 2 T residence. "
        "No measured affinity."
    )


class Maf1PtenOutput(MNTTemplate):
    source = (
        "PMID 26910647, direction only: MAF1 raises PTEN promoter "
        "activity. Occupied elements take the l04_mnt completion "
        "share, with rapid processing and export."
    )


vacant, bound = states = tuple(cell.stock(nucleus, key, U) for key in (
    "pten_maf1_element_vacant", "pten_maf1_element_bound",
))
# Active MAF1 keeps its one policy in l04_maf1. Every stock declared
# here is drawn by one component. The induced message keeps its decay
# and translation in l07_pten_p53.
parts: tuple[Component, ...] = (
    Maf1Element(free=maf1, vacant=vacant, bound=bound, opened=ac.opened,
                closed=ac.closed).named("l04_pten_maf1_binding"),
    Maf1PtenOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=pten.message).named("l04_pten_maf1_output"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U}
