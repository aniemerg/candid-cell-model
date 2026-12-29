"""Build the ARID1B npBAF complement upstream of SMARCA2 capture.

R-HSA-9934021, PMID 17640523 and 23785148. Choose the SMARCD1
scaffold shared with esBAF. Assume ARID1B incorporation precedes
capture of a PHF10 and SS18 allotment. This order is illustrative.
Release of both partners upon neuronal exchange can replenish the
same allotment. Free PHF10 alone competes for esBAF recruitment.

One complete progenitor complement holds a scaffold, ARID1B, SS18
and PHF10. Its motor-bound form also holds SMARCA2 and ACTL6A.
During neuronal exchange the scaffold and ARID1B remain committed,
including after dissociation into the neuronal partner stock. No
hepatocyte copy-number calibration for these neural input cohorts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_crest import displaced
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_esbaf_arid import scaffold
from runs.contributions.l07_npbaf import free_phf10, phf10
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ProgenitorPartners(BAF45Binding):
    source = "R-HSA-9934021. Borrow esBAF ARID1A 1/(U T) capture and 2 T residence throughout."


arid1b = cell.stock(nucleus, "free_arid1b", U)
ss18 = cell.stock(nucleus, "free_ss18", U)
core = cell.stock(nucleus, "progenitor_arid1b_core", U)
parts: tuple[Component, ...] = (
    ProgenitorPartners(scaffold=scaffold, partner=arid1b, assembled=core).named("np_arid1b"),
    ProgenitorPartners(scaffold=ss18, partner=free_phf10, assembled=displaced).named("np_ss18_phf10"),
    ProgenitorPartners(scaffold=core, partner=displaced, assembled=phf10).named("np_complement"),
    *(RemodelerAccess(pool=s).named("np_access_" + s.key.replace(".", "_"))
      for s in (scaffold, core, displaced, phf10)),
)
start: dict[Stock, Quantity] = {arid1b: 0 * U, ss18: 0 * U, core: 0 * U}
