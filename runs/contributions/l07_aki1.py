"""Mitotic CC2D1A capture by cyclin B1-CDK1 and subsequent SCC1 access.

OPM-P14635-Q6P1N0, PMID 20171170. CDK1 phosphorylates Aki1 S208.
Use the reported kinase dependence of SCC1 association to represent
only the incremental contact. Specific sufficiency of S208 is assumed.
Select the interval after envelope breakdown, using free RAD21 as
accessible kleisin. Leave the optional STAG3 partner sets absent.
No redistribution of pre-established chromosomal cohesion inferred.

With matched CDK1-cyclin B1 and APC/C compare added Aki1 input for
available kinase, cyclin tagging and SCC1 capture. Count both kinase
chains during docking. Each productive transfer releases an intact
pair and leaves one phosphate on free or SCC1-bound Aki1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_prp4_srsf1 import Prp4Priming
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rad21 import rad21, atp_c, adp_c
from runs.contributions.l09_ccnb1 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AkiTransfer(Prp4Priming):
    source = "Assume 0.5 T capture and 0.5 T transfer at unit stocks on the PRP4K encounter scale."


class SccContact(BAF45Binding):
    source = "Assume one accessible RAD21 per phosphorylated Aki1, 1/(U T) capture and 2 T dwell."


incoming, held, marked, bound = (
    cell.stock(cytosol, key, U) for key in (
        "mitotic_cc2d1a", "cdk1_ccnb1_cc2d1a", "s208p_cc2d1a", "s208p_cc2d1a_rad21",
    )
)
parts: tuple[Component, ...] = (
    AkiTransfer(kinase=pair, substrate=incoming, held=held, primed=marked, atp=atp_c, adp=adp_c),
    SccContact(scaffold=marked, partner=rad21, assembled=bound),
    RemodelerAccess(pool=rad21).named("free_rad21_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (incoming, held, marked, bound)}
