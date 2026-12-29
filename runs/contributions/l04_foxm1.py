"""Let promoter-bound FOXM1 change SKP2 supply and hence SCF competition.

R03 Q08050 GO:0000977 IDA 378680 supports DNA binding. Human promoter
association and expression data (PMC1316960) identify SKP2 as a target.
Assume CKS1 remains available, as in the existing SCF model. An optional
FOXM1 pulse selects the competent state. No cell-cycle timing is inferred.

Reuse the TEAD1 exchange assumptions and 0.01 U maximum weight within
the background Pol II cohort. Use a simple effective translation and
nuclear delivery term of 1/T per message, as in l04_pax8. Add the
inducible input to the same synthesis flow as the basal 0.05 U/T.
No new receptor stock, tagging or client turnover reaction is needed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_pax8 as pax, l04_tead1 as sites
from runs.contributions import l09_skp2 as scf, transcription as tx, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class Foxm1Occupancy(sites.TeadOccupancy):
    source = "Q08050. Assume one competent FOXM1 unit per available SKP2 promoter."


class Skp2Template(mnt.MNTTemplate):
    source = "PMC1316960. Only occupied promoters contribute to inducible SKP2 expression."


class Skp2Delivery(pax.NisSupply):
    source = "Lump SKP2 translation and recruitment of available CKS1 into competent supply."


factor = cell.stock(nucleus, "competent_foxm1", U)
site = cell.stock(nucleus, "skp2_promoter", U)
occupied = cell.stock(nucleus, "foxm1_skp2_promoter", U)
message = cell.stock(cytosol, "skp2_mrna", U)
inactive = cell.stock(cytosol, "inactive_skp2_mrna", U)
occupancy = Foxm1Occupancy(factor=factor, site=site, occupied=occupied)
template = Skp2Template(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
decay = tr.MessageDecay(message=message, inactive=inactive).named("skp2_decay")
supply, = (part for part in scf.parts if isinstance(part, Synthesis) and part.protein.key == scf.receptor.key)
delivery = Skp2Delivery(message=message, delivery=supply.produce)
# One policy for competent FOXM1, taken by promoter binding here and by
# PP2A B55 dephosphorylation (l06_foxm1_pp2a).
parts: tuple[Component, ...] = (
    occupancy, template, decay, delivery,
    Access(pool=factor).named("competent_foxm1_access"),
)
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U,
}
