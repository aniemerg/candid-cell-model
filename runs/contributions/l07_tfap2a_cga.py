"""R-HSA-8864412. An AP-2alpha dimer on the CGA upstream element.

Johnson 1997 (PMID 9182571, JEG-3 trophoblast and AP-2-deficient
Hep-G2 cells; footprinting, supershift and cotransfection) places
AP-2 on the upstream regulatory element of the human alpha-subunit
promoter, -186 to -156, and reports 3 to 6-fold stimulation of that
promoter by cotransfected AP-2 in Hep-G2. LiCalsi 2000 (PMID
10648798, JEG-3) identifies AP-2gamma on the trophoblast-specific
element and finds both alpha and gamma expressed. The fold is a
reporter ratio in another cell, not a rate here.

Use the existing AP-2alpha homodimer of l07_tfap2a. TFAP2C is not in
the cell and is not added. The dimer is the limiting partner: one
dimer holds one upstream element, and each dimer held is lost to the
CDH1, TGFA and ESR1 footprints of the same factor. The element is
separate from the junctional element that DLX2 and MSX1 contest in
l07_dlx2, so the two cohorts add. Its output joins the one existing
CGA message of l07_dlx2 and follows that module's translation and
SEC61 entry into the free ER alpha chain of l09_cga. More alpha then
shifts pairing among the LH, FSH, CG and TSH beta chains and their
COPII demand.

Conditional on a trophoblast-like nucleus. AP-2alpha alone does not
make that context, so elements start at zero. Supply 0.001 U of
background locus weight with AP-2alpha and compare alpha chain
partition with and without the dimer. The cAMP rise in AP-2alpha
message (PMID 10648798) and the beta-subunit promoter sites are not
assigned.

Count two AP-2alpha per occupied element. The message, chain and
signal balances stay with l07_dlx2. Implemented and parsed only,
not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_dlx2 import message
from runs.contributions.l07_tfap2a import dimer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Ap2UpstreamElement(PromoterBinding):
    source = (
        "PMID 9182571. One dimer per element. Borrow the open-dependent "
        "1/(U T) capture and 2 T residence of E2F-scale occupancy."
    )


class Ap2CgaOutput(MNTTemplate):
    source = (
        "PMID 9182571. Borrow the l04_mnt completion share per occupied "
        "element, equal to the DLX2-bound weight, with export implicit."
    )


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "cga_ap2_element_vacant", "cga_tfap2a_dimer",
))
# The dimer has its one policy in l07_tfap2a. The message is drawn only
# by its decay in l07_dlx2. Both element states are drawn by one component.
parts: tuple[Component, ...] = (
    Ap2UpstreamElement(free=dimer, vacant=vacant, bound=bound, opened=ac.opened,
                       closed=ac.closed).named("l07b_cga_ap2_binding"),
    # Dimer release and the CITED2 and p300 dock (l07_cited2_ap2) both
    # draw on the occupied element. Its one policy sits here with the owner.
    Access(pool=bound).named("l07b_cga_ap2_bound_access"),
    Ap2CgaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=message).named("l07b_cga_ap2_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in sites}
