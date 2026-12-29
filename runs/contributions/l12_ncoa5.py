"""Q9HCD5. PMID 11113208 supports CIA association with estrogen
receptor. PMID 15073177 reports estrogen-dependent CIA and TIP30
occupancy at MYC. Model only a permissive coactivator state without
TIP30. The positive contribution of this fraction is a hypothesis,
not a general sign for NCOA5 across promoters.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_elavl1 import message
from runs.contributions.l07_ncoa1 import SRC1Recruitment
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Coactivation(SRC1Recruitment):
    source = (
        "Assume one NCOA5 per active ESR1 dimer with the SRC1 encounter "
        "rate of 1/(U T) and 2 T residence. Keep both proteins stable."
    )


class MycSite(PromoterBinding):
    source = "Borrow AFP chromatin gating for a single ESR1-responsive contact."


class MycOutput(MNTTemplate):
    source = (
        "Assume 0.001 U background Pol II allocation as for TFF1 and "
        "rapid export to the HuR-accessible MYC pool. Track a short "
        "pulse without constitutive message loss."
    )


mobile, pair, vacant, occupied = (
    cell.stock(nucleus, name, U) for name in (
        "free_ncoa5", "esr1_ncoa5", "myc_estrogen_site", "myc_site_esr1_ncoa5",
    )
)
parts: tuple[Component, ...] = (
    Coactivation(scaffold=esr1, partner=mobile, assembled=pair).named("ncoa5_coactivation"),
    Access(pool=pair).named("esr1_ncoa5_access"),
    MycSite(free=pair, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    MycOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=occupied, message=message),
)
# Compare TFF1 and MYC translation across NCOA5 supplies. Count pair
# and occupied in both partners. l06_elavl1 owns both translation routes.
start: dict[Stock, Quantity] = {mobile: 0 * U, pair: 0 * U, vacant: 0.001 * U, occupied: 0 * U}
