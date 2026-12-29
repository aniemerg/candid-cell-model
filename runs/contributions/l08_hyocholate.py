"""MAR10103. Link the ER-accessible HCA pool of UGT2A1 and
UGT2B7 to the surface pool before secretion. Assume equal effective
volumes, 1/T passive access as in l08_mrp2_pigment. No identified
ER carrier assigned. Include conjugation as a sensitivity branch,
using SLC27A5 and BAAT on the same basis as returning cholate
(PMID 17256745, human peroxisomal BAAT). HCA selectivity unknown.

Compare free vs taurine-bound HCA secretion and ER glucuronate
use with changing taurine. Count one ATP to AMP per ligation, one
CoA held until conjugate release and one taurine per taurohyocholate.
Include both glucuronides and BAAT-bound HCA in the C24 balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_hca6 import hca
from runs.contributions.l06_returning_tca import ReturningTaurineCapture, ba, local
from runs.contributions.l08_oatp1b1 import free_hca, taurohyo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HyocholatePassage(Component):
    source = "Assume reversible 1/T passage of accessible free acid with buffered charge."
    er: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    passage = parameter(1 / T, nonnegative=True)
    leave = flow(source=er, target=cyt, rate=passage * er, publish_total=True)
    enter = flow(source=cyt, target=er, rate=passage * cyt, publish_total=True)


ester = cell.stock(cytosol, "hyocholoyl_coa", U)
held = cell.stock(ba.peroxisome, "baat_returning_hyocholate_taurine", U)
parts: tuple[Component, ...] = (
    HyocholatePassage(er=hca, cyt=free_hca),
    Access(pool=free_hca).named("cytosolic_hyocholate_access"),
    ba.BileAcidLigase(ligase=ba.ligase, bile=free_hca, carrier=ba.free_coa, ester=ester,
                      donor=ba.atp_c, spent=ba.amp, phosphate=ba.ppi).named("slc27a5_hca"),
    ReturningTaurineCapture(enzyme=ba.active, donor=ester, taurine=local, complexed=held,
                            free=ba.free_coa, product=taurohyo).named("baat_hca_taurine"),
)
start: dict[Stock, Quantity] = {ester: 0 * U, held: 0 * U}
