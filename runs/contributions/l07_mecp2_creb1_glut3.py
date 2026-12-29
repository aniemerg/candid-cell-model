"""A MeCP2:CREB1 complex on methylated SLC2A3 CpGs supplies GLUT3.

R-HSA-9022175. PMID 23493374 (mouse postnatal neurons and HT22
hippocampal cells) found a CpG island 5' of Glut3 whose
methylation rose about 2.5-fold from day 3 to day 14 while Glut3
expression rose. Methylated CpGs alone inhibited a reporter. Mecp2
and Creb1 associated, Mecp2 binding to the methylated CpGs depended
on Creb1 recruitment and not on HDAC1, and depleting either or
disrupting binding lowered Glut3. Mouse data, transferred in
direction only. The abstract does not require phosphorylated Creb1
and gives no rate or occupancy.

Free MeCP2 and free unphosphorylated CREB1 form one complex.
Assume 1:1, a 1 T encounter at unit partners and 2 T residence.
The complex binds a methylated SLC2A3 CpG cohort, absent by
default and supplied only for a postnatal neuron comparison. A
methylated cohort without the complex has no output, the reported
suppression. MeCP2 alone at these CpGs is not modeled, a lower
bound on its occupancy. The message adds linearly to the optional
surface GLUT3 supply of l08_glut3, which absorbs translation and
delivery, at an assumed 1/T per message unit. GLUT3 loss stays
with its owner.

Free CREB1 starts absent, so it is the limiting partner unless
supplied. RSK marking for CBP and the MITF and EGR1 routes compete
for it. MeCP2 is shared with BDNF, MET, TRPC3 and other CpG sites.
Compare CREB1 low and high at a matched cohort. Follow surface
GLUT3 and the galactose entry modeled for it. One MeCP2 and one CREB1 per
complex, on or off the gene. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_creb1 as creb, l07_mecp2 as reader, l08_glut3 as target
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_pax8 import NisSupply
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ReaderCrebContact(SkaPairing):
    source = (
        "PMID 23493374 co-immunoprecipitation for the association only. Assume "
        "1 T encounter at unit partners and 2 T residence. Both return intact."
    )


class CpgIslandCapture(reader.MethylSiteCapture):
    source = "PMID 23493374 for Creb1-dependent Mecp2 occupancy. Borrow 1 T capture and 2 T residence."


class Glut3Output(MNTTemplate):
    source = "PMID 23493374 for direction. Borrow the background Pol II completion share and rapid export."


class Glut3Supply(NisSupply):
    source = "Assume 1/T surface GLUT3 arrival per message unit, added to the optional supply of l08_glut3."


complex_, site, occupied = (cell.stock(nucleus, key, U) for key in (
    "mecp2_creb1", "slc2a3_methylated_cpg", "slc2a3_methylated_cpg_mecp2_creb1",
))
message, inactive = (cell.stock(cytosol, key, U) for key in ("slc2a3_mrna", "slc2a3_inactive_mrna"))
# Free MeCP2 and free CREB1 keep their one policy each, in l07_mecp2 and
# l05_ednrb. The complex is drawn by separation and by gene capture.
parts: tuple[Component, ...] = (
    ReaderCrebContact(first=reader.mecp2, second=creb.free, pair=complex_).named("l07_mecp2_creb1_contact"),
    RemodelerAccess(pool=complex_).named("l07_mecp2_creb1_access"),
    CpgIslandCapture(factor=complex_, site=site, occupied=occupied).named("l07_slc2a3_mecp2_creb1_capture"),
    Glut3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l07_slc2a3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_slc2a3_decay"),
    Glut3Supply(message=message, delivery=target.supply.produce).named("l07_slc2a3_supply"),
)
# The methylated cohort starts absent. Supply about 0.001 U for the comparison.
start: dict[Stock, Quantity] = {s: 0 * U for s in (complex_, site, occupied, message, inactive)}
