"""DLX5 drives the RUNX2 distal promoter beside the estrogen element.

Reactome R-HSA-9007707 (release 99, nucleoplasm): DLX5, or DLX6, binds
the RUNX2 gene promoter. Measured:
- Lee et al. 2005 (J Biol Chem 280:35579, PMID 16115867): Dlx5
  specifically regulates Runx2 expression from the distal promoter by
  binding homeodomain-response elements in it. The isoform is named
  type II there; the distal-promoter product is the one l04b_runx2_esr1
  calls Runx2-I after Kammerer. The two names are conventions for the
  same transcript, which is why this module writes that message rather
  than a second one.
- Robledo et al. 2002 (Genes Dev 16:1089, PMID 12000792): Dlx5 and Dlx6
  are essential for craniofacial, axial and appendicular skeletal
  development, the context for a homeodomain input to this gene.
Neither abstract gives an element count, an occupancy, a fold change or
a rate.

A second element on the promoter that already has one.
l04b_runx2_esr1 gave RUNX2 its source: an estrogen response element on
the distal promoter, templating the Runx2-I message that is translated
into the eligible RUNX2 pool. The homeodomain elements Lee reports sit
in the same promoter, so this file adds that arm to the same cohort and
the same transcript, as l04_npas4_bdnf does for BDNF promoter I.

Reused stocks, nothing new. Free nuclear DLX5 is the pool of l07_dlx5,
with its one policy there, which also takes the SP7 promoter in l05_sp7
and the targets of its own module. The promoter cohort, the message,
its decay and the translation all stay with l04b_runx2_esr1; the
promoter's one policy is added there with this change, since the two
arms now draw on it.

Model. One DLX5 takes a vacant distal promoter with the open-chromatin
gate and returns it on release. The occupied element takes the same
small Pol II completion share the estrogen element takes, so the two
inputs are alternatives on one promoter copy rather than additive on
the same copy.

What changes. RUNX2 output now follows a homeodomain factor as well as
estrogen receptor. Because DLX5 also occupies the SP7 promoter, a
DLX5 pulse raises RUNX2 and SP7 together, which is the pairing
l05_sp7 then forms, and every element DLX5 holds here is one fewer SP7
site it can open. Downstream, more RUNX2 reaches SP7 pairing and its
UCMA output, the SMAD6 OSE2 element, the BGLAP and COL1A1 promoters
with their RB1 and YAP1 states, the HEY1 and HDAC6 holds, the ZNF521
attenuation and SCF-SKP2 tagging. Sum the vacant, estrogen and
homeodomain states for the promoter.

Assumed. One DLX5 per promoter, with the open-dependent 1/(U T)
encounter and 2 T residence the other single-factor promoter contacts
in this cell use, and the same completion share as the estrogen arm:
the binding and the direction are measured, these are not. Lee reports
several homeodomain-response elements; one occupancy stands for them.
DLX6, the listed alternative, has no stock, and the BMP2 input the
event names as a regulator is not represented here: both are unknown,
not zero. MSX2, which opposes DLX5 at this promoter in the wider
literature, is not assigned. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04b_runx2_esr1 as gene, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_dlx5 import dlx
from runs.nuclear_inventory import cell, nucleus


class HomeodomainElement(PromoterBinding):
    source = (
        "R-HSA-9007707; PMID 16115867: Dlx5 binds homeodomain-response "
        "elements in the Runx2 distal promoter. One DLX5 per promoter, "
        "standing for the several elements. Borrow the open-dependent "
        "1/(U T) encounter and 2 T residence of the other single-factor "
        "promoter contacts. No measured affinity."
    )


occupied = cell.stock(nucleus, "runx2_distal_promoter_dlx5", U)
# Free DLX5 keeps its one policy in l07_dlx5. The distal promoter gains
# a second draw here, so its one policy is added in its owner's file,
# l04b_runx2_esr1, which also keeps the message, its decay and the
# translation. This state is drawn only by its own release.
parts: tuple[Component, ...] = (
    HomeodomainElement(free=dlx, vacant=gene.vacant, bound=occupied, opened=ac.opened,
                       closed=ac.closed).named("l04_runx2_dlx5_binding"),
    gene.Runx2DistalOutput(productive=ac.productive, actb=tx.actb_available,
                           aldh2=tx.aldh2_available, available=occupied,
                           message=gene.message).named("l04_runx2_dlx5_output"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
