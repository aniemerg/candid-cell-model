"""Q5VWG9. PMID 17884155 supports H3K4me3 recognition by TAF3.
PMC3588593 supports TAF3-dependent p21 expression in human cells.
Transfer the positive sign only to a conditional p53-responsive
interval. Use the existing TFIID pool with one TAF3 per unit.
Assume p53 engages before TFIID, sampling one accessible K4me3
from the shared pool. This does not establish local methylation
or a requirement for every basal p21 transcript.

At fixed p53 and CDKN1A slots compare K4me3 availability. Track
TAF1 left for CCND1, free p53 for SFN and p21 delivered to PSME3.
Share the effective site with TAp63 and count one competent p53
set per intermediate or recruited state. The latter additionally
holds one intact TFIID and one protected K4me3 until release.
Use the same message and ribosome allocation as l07_noc2l.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l07_jup import p53
from runs.contributions.l07_nurd_bridge import NuRDBridge
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l09_taf1 import active
from runs.nuclear_inventory import cell, nucleus


class TafReader(NuRDBridge):
    source = "Borrow effective three-part capture 1/(U² T) and 2 T residence, pooling local contacts."


bound = cell.stock(nucleus, "cdkn1a_p53", U)
recruited = cell.stock(nucleus, "cdkn1a_p53_tfiid_h3k4me3", U)
parts: tuple[Component, ...] = (
    p.P21Site(free=p53, vacant=p.vacant, bound=bound, opened=ac.opened, closed=ac.closed).named("cdkn1a_p53"),
    RemodelerAccess(pool=p.vacant).named("cdkn1a_site_access"),
    RemodelerAccess(pool=bound).named("cdkn1a_p53_access"),
    TafReader(available=bound, mbd=active, gatad=me3, bound=recruited),
    p.P21Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=recruited, message=p.message).named("cdkn1a_taf3_output"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, recruited: 0 * U}
