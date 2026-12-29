"""Q13324. CRH as the weak third partner of surface CRHR2.
At matched outside CRH vary CRHBP, or add a UCN1 or UCN2 pulse, and
compare CRH-occupied CRHR2, the free surface receptor left for the
urocortins and Gs turnover. One CRH and one receptor per occupied
site, both returned on release. Initial response only. No entry,
arrestin step or hormone clearance is assigned to the CRH-bound site.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_crhbp import crh
from runs.contributions.l11_ucn2 import UrocortinResponse, receptor, beta2, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CrhAtCrhr2(UrocortinResponse):
    source = (
        "UniProt Q13324 (CRHR2 binds CRH, UCN, UCN2 and UCN3). "
        "PMID 7477349 (Vaughan 1995, transfected CRF-R2beta cells) "
        "urocortin binds and activates type 2 receptors more potently "
        "than CRF. Borrowed ratio, about 40-fold weaker CRF binding "
        "(Ki near 17 nM against 0.4 nM, as recalled from that paper's "
        "table and not re-read here). PMID 11329063 and PMC30227 give "
        "subnanomolar Ki for the type 2 selective urocortins. Assumed: "
        "the whole ratio sits in a shorter residence, 20/T escape "
        "against 0.5/T, at the matched 0.5/(U T) association, so the "
        "CRH midpoint is 40 U on the scale where UCN2 is 1 U. The split "
        "between on and off rates is unmeasured here and replaceable. "
        "Borrowed: the UCN2 unit Gs exchange rate per occupied site, "
        "as a null comparison of efficacy. The measured cAMP potency "
        "gap is smaller than the binding gap, which this null absorbs."
    )


# Owned here: the CRH-occupied receptor. The receptor, CRH, Gs and
# guanine nucleotide stocks keep their owners and their one policy each
# (crhr2_binding_or_loss, outside_crh_access, ADRB1 and cyclase files).
# Only `leave` spends the occupied site, so it needs no policy.
occupied = cell.stock(cytosol, "crh_crhr2", U)
parts: tuple[Component, ...] = (
    CrhAtCrhr2(receptor=receptor, ligand=crh, occupied=occupied, trimer=beta2.trimer,
               alpha=beta2.active, pair=partner, donor=gtp, released=gdp,
               escape=20 / T).named("l06_crh_crhr2_exchange"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
