"""R-HSA-9623415. FOXO3 at the IGFBP1 insulin response element, through to secretion.

Hall 2000 (PMID 10913147) reports that overexpressed FKHRL1
stimulates transcription from reporters carrying the IGFBP-1
insulin response element and that insulin represses it. Tang 1999
(PMID 10358014) finds FKHR binding that sequence in vitro and Akt
suppressing its activation. Brunet 1999 (PMID 10102273) has Akt
phosphorylating FKHRL1, which then associates with 14-3-3 and
stays cytoplasmic. Yang 2002 (PMID 11779849, HepG2) adds an AFX
variant. Hall 2000 also notes that at normal FKHRL1 levels another
protein must mediate the insulin response. No rate or fold is given.

The cell had IGFBP1 only as fixed extracellular carrier forms
(l02_igfbp1) with no gene. Add one source. One available nuclear
FOXO3 of l04_foxo3 binds a supplied response element. The message
is translated at SEC61 into the ER, leaves on shared COPII
capacity and is secreted from the Golgi as phosphorylated IGFBP1,
the form HepG2 cells secrete (PMID 1715565). Outside it holds
released IGF1 with the long residence l02_igfbp1 gives that form,
so less IGF1 is free for IGF1R and the other carriers.

That closes a loop the cell did not have. Existing FOXO3 export by
YWHAZ lowers available FOXO3, so less IGFBP1 is made. No insulin
or IGF1 stock is read here: the growth factor signal reaches this
gene only through whatever already changes available FOXO3.

What limits. The element is 0.1% of background locus weight when
supplied, so FOXO3 saturates it and message output is the slow
step. Each occupied element withholds one FOXO3 from the G6PC1,
CDKN1A and PAX7 inputs. Nascent chains draw SEC61 sites, ribosomes
and COPII capacity shared with the other secretory cargo.

Assumed. One FOXO3 per element. All secreted chains carry the
phosphate, whose kinase and ATP are not represented. A source
needs a loss, so free phosphorylated carrier is cleared at an
assumed 0.05/T, which absorbs dilution, proteolysis and
dephosphorylation. IGF1-bound carrier is protected until it lets
go. FOXO1 has no stock and nuclear FOXO4 exists only as a
JNK-marked form. Both are unknown here, not zero.

Conditional on a hepatic nucleus: the element starts at zero.
Supply 0.001 U and compare free IGF1 and IGF1R capture at high and
low available FOXO3. Count one chain per completion through ER,
COPII, Golgi and outside. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs import protein_turnover as pt
from runs.contributions import l02_igfbp1 as carrier, l06_secretory as entry, l11_copii as coat
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class IreBinding(PromoterBinding):
    source = (
        "PMID 10913147, 10358014. One FOXO3 per element. Borrow the "
        "open-dependent 1/(U T) capture and 2 T residence used for "
        "FOXO3 at G6PC1 in l07_foxo3_g6pc."
    )


class IgfbpOutput(MNTTemplate):
    source = "PMID 10913147, direction only. Borrow the l04_mnt completion share per occupied element."


class IgfbpEntry(entry.LuminalTransit):
    source = (
        "Borrow unit SEC61 capture and 1 T transit from l06_secretory. "
        "Signal removal, folding and disulfides are implicit."
    )


class Secretion(coat.SurfaceDelivery):
    source = (
        "Borrow the 0.5/T Golgi dispatch of l11_copii for constitutive "
        "secretion. PMID 1715565: the secreted hepatic form is phosphorylated."
    )


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "igfbp1_ire_vacant", "igfbp1_ire_foxo3",
))
message, inactive, busy, er, loaded, outbound, golgi = cytosolic = tuple(
    cell.stock(cytosol, "igfbp1_" + stage, U)
    for stage in ("message", "inactive_message", "sec61", "er", "copii", "outbound", "golgi")
)
# FOXO3, SEC61 sites, ribosomes and COPII capacity each have one policy
# with their owners. Free phosphorylated carrier is now drawn by IGF1
# capture and by clearance, so its policy is added in l02_igfbp1. The
# vacant element has a second draw from the FOXO4 arm of
# l04b_igfbp1_foxo4, so its one policy is published here with the
# declaration. Every other stock declared here is drawn by one component.
parts: tuple[Component, ...] = (
    IreBinding(free=foxo3, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_igfbp1_foxo3_binding"),
    RemodelerAccess(pool=vacant).named("l07b_igfbp1_ire_access"),
    IgfbpOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("l07b_igfbp1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_igfbp1_message_decay"),
    IgfbpEntry(template=message, channel=entry.site, ribosome=entry.free, complex_=busy,
               lumen=er).named("l07b_igfbp1_sec61_entry"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l07b_igfbp1_er_exit"),
    Secretion(arrived=golgi, exposed=carrier.marked).named("l07b_igfbp1_secretion"),
    pt.degradation(carrier.marked, 0.05 / T,
                   source="Assume 20 T pericellular clearance of free phosphorylated IGFBP1."),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in sites}, **{s: 0 * U for s in cytosolic}}
