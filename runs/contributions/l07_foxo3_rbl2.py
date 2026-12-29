"""Nuclear FOXO3 on the RBL2 gene supplies p130 for cell cycle exit.

R-HSA-9620788. PMID 11884591 (Mol Cell Biol 2002, nontransformed
and human colon carcinoma cells) found that PKB-regulated AFX
(FOXO4) and FKHR-L1 (FOXO3a) directly control p130 transcription,
raising p130 protein, shifting it to G0 forms and increasing
p130:E2F-4 complexes, with reversible arrest and little apoptosis.
The abstract gives no fold change, rate or binding site.

p130 in l10_rbl2_cdk4 had only a zero optional supply. Add one
RBL2 template bound by nuclear FOXO3, the family member with a
free nuclear stock whose YWHAZ export stands for the PKB input.
FOXO4 has only a JNK-marked form and FOXO1 none, both left out as
unknown, not zero. The message adds linearly to that existing
effective supply, which absorbs translation and import, at an
assumed 1/T per message unit. Contact rates and the 0.001 U
template weight are borrowed. p130 loss and CDK4 release stay with
their owner.

FOXO3 is the limiting partner when YWHAZ exports it. Compare FOXO3
nuclear and exported at matched E2F4:DP1 and cyclin D-CDK4. Follow
free p130, the p130:E2F4:DP1 module, and the E2F4:DP1 left for
p107, Multicilin and the SMAD repressor on MYC. The same FOXO3 is
drawn by catalase, CAV1, CDKN1A and the SMAD contact. One FOXO3
per occupied template, returned intact. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_rbl2_cdk4 as target, transcription as tx, translation as tr
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_pax8 import NisSupply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class FoxoRblSite(PromoterBinding):
    source = "PMID 11884591 for direct control. Borrow open-dependent 1/(U T) binding and 2 T residence."


class RblOutput(MNTTemplate):
    source = "PMID 11884591 for direction. Borrow the background Pol II completion share and rapid export."


class RblSupply(NisSupply):
    source = "Assume 1/T p130 arrival per message unit, added to the optional supply of l10_rbl2_cdk4."


site, occupied = (cell.stock(nucleus, key, U) for key in ("rbl2_promoter", "rbl2_promoter_foxo3"))
message, inactive = (cell.stock(cytosol, key, U) for key in ("rbl2_mrna", "rbl2_inactive_mrna"))
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.rbl2)
# Free FOXO3 keeps its one policy in l01_pax7. The template states are
# each drawn by one component.
parts: tuple[Component, ...] = (
    FoxoRblSite(free=foxo3, vacant=site, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l07_rbl2_foxo3_contact"),
    RblOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=occupied, message=message).named("l07_rbl2_foxo3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_rbl2_decay"),
    RblSupply(message=message, delivery=supply.produce).named("l07_rbl2_supply"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {site: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U}
