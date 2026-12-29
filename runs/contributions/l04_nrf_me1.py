"""R-HSA-9761854 and PMID 22789539 support positive ME1 response
to NFE2L2. Model the inducible increment with existing nuclear
NFE2L2:small Maf pairs. Direct occupation of one accessible element
with either partner is a hypothesis for this black-box event. No
CHD6 dependence inferred. Allocate at most 0.001 U background Pol II
weight and fold maturation and export into template production.

At equal NFE2L2, compare promoter allotments for NQO1 recruitment,
ME1 dimer and tetramer assembly, cytosolic malate and NADPH.
Count each occupied site in its respective dimer balance. Add one
assembly-ready chain per translation, two per dimer and four per
tetramer. Retain existing basal tetramer supply and loss. Human
hepatocyte total (~30000 copies/cell, PMID 35579278 EV2 Tab3 row
4402) does not identify active fraction or calibrate U.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_chd6 as k, l07_mafg as g, transcription as tx, translation as tr
from runs.contributions.l03_me1_assembly import monomer
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NrfElement(k.NqoSite):
    source = "Assume NQO1-like 1/(U T) capture and 2 T residence for either small Maf partner."


site, first, second = nuclear = tuple(cell.stock(nucleus, name, U) for name in (
    "me1_inducible_site", "me1_nfe2l2_mafk", "me1_nfe2l2_mafg",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, name, U) for name in (
    "me1_inducible_mrna", "me1_inactive_mrna", "me1_ribosomes",
))
parts: tuple[Component, ...] = (
    Access(pool=site).named("me1_element_access"),
    *(part for pair, held, label in ((k.pair, first, "me1_mafk"), (g.pair, second, "me1_mafg")) for part in (
        NrfElement(free=pair, vacant=site, bound=held, opened=ac.opened, closed=ac.closed).named(label),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=held, message=message).named(label + "_output"),
    )),
    tr.MessageDecay(message=message, inactive=inactive).named("me1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=monomer).named("me1_chain"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in nuclear + cyt}
