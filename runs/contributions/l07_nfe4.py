"""An optional erythroid NF-E4:CP2 pulse supplies existing HBG1 translation.

Q86UQ8 IPI 516014 and IDA 516018, PMID 11003662, report interaction
and gamma promoter binding in human fetal erythroid cells. Represent the
activating long isoform only. Assign the gamma response to the existing
HBG1 cohort without resolving HBG2. Compare a 1 U NF-E4 pulse with and
without CP2, via occupied weight, exported templates and gamma synthesis.

Reserve 0.01 U of background Pol II weight as in l04_tead1. Assume the
erythroid pulse is separate from unrelated tissue-specific allocations.
Use one effective unit of each factor per occupied site. Factor pools are
closed over 4 T. Keep maturation, export and transcript loss as in the
existing short HBG1 scenario, with templates available after completion.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l03_portland as portland, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class StageSelectorBinding(TeadOccupancy):
    source = "PMID 11003662. Assume 1 T unit-input capture, 2 T residence for both steps."


class GammaOutput(MNTTemplate):
    source = "Q86UQ8. Occupied promoter weight controls the additional gamma cohort."


nfe4 = cell.stock(nucleus, "nfe4_long", U)
cp2 = cell.stock(nucleus, "free_tfcp2", U)
selector = cell.stock(nucleus, "nfe4_cp2", U)
site = cell.stock(nucleus, "available_hbg1_promoter", U)
bound = cell.stock(nucleus, "occupied_hbg1_promoter", U)
start: dict[Stock, Quantity] = {
    nfe4: 0 * U, cp2: 1 * U, selector: 0 * U, site: 0.01 * U, bound: 0 * U,
}
assembly = StageSelectorBinding(factor=nfe4, site=cp2, occupied=selector).named("nfe4_cp2_pair")
binding = StageSelectorBinding(factor=selector, site=site, occupied=bound).named("hbg1_capture")
template = GammaOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=portland.message,
)
parts: tuple[Component, ...] = (
    assembly, binding, template, RemodelerAccess(pool=selector).named("selector_access"),
)
