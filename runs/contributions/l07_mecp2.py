"""Additional methylated sites compete with a neuronal BDNF promoter for MeCP2.

P51608 IDA 296125 supports corepression. PMID 14593183 reports MeCP2
occupancy and repression at the activity-responsive BDNF promoter in
neurons. Use an independently designated methylated promoter cohort.
The separate l07_dnmt1.full pool represents other methylated DNA,
which can compete for MeCP2. No maintenance site is assumed to be BDNF.

For this conditional comparison supply 0.01 U methylated promoter weight
from the unassigned Pol II share. Compare with and without 1 U pre-existing
maintained CpGs. Assume a stable reader cohort, no activity-dependent
release stimulus and one effective site per reader. Include occupied
background sites in the maintained CpG balance. End at template turnover.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.contributions.l07_dnmt1 import full
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MethylSiteCapture(TeadOccupancy):
    source = "P51608. Equal 1 T capture at unit inputs and 2 T residence for both site types."


class BdnfTemplate(MNTTemplate):
    source = "PMID 14593183. Assume only free promoter weight feeds the BDNF transcript cohort."


mecp2 = cell.stock(nucleus, "free_mecp2", U)
promoter = cell.stock(nucleus, "methylated_bdnf_promoter", U)
repressed = cell.stock(nucleus, "bdnf_mecp2", U)
occupied = cell.stock(nucleus, "other_cpg_mecp2", U)
message = cell.stock(cytosol, "bdnf_mrna", U)
inactive = cell.stock(cytosol, "inactive_bdnf_mrna", U)
start: dict[Stock, Quantity] = {
    mecp2: 1 * U, promoter: 0 * U, repressed: 0 * U, occupied: 0 * U,
    message: 0 * U, inactive: 0 * U,
}
target = MethylSiteCapture(factor=mecp2, site=promoter, occupied=repressed).named("mecp2_bdnf")
other = MethylSiteCapture(factor=mecp2, site=full, occupied=occupied).named("mecp2_background")
template = BdnfTemplate(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=promoter, message=message,
)
parts: tuple[Component, ...] = (
    target, other, template, RemodelerAccess(pool=mecp2).named("mecp2_access"),
    # MeCP2 release, SIN3A docking (l07_mecp2_sin3a) and SMRT-HDAC3 capture
    # (l04_mecp2_ncor) all draw on the bound sites. Their one policy each
    # sits here with the owner.
    RemodelerAccess(pool=repressed).named("bdnf_mecp2_access"),
    RemodelerAccess(pool=occupied).named("other_cpg_mecp2_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("bdnf_decay"),
)
