"""R-HSA-9623168. FOXO3 on the insulin response sequences of G6PC1.

Onuma 2006 (PMID 16840535, fusion genes and gel retardation)
reports two adjacent insulin response sequences in the glucose
6-phosphatase catalytic subunit promoter that bind FOXO1a and
FOXO3a, with binding that correlates with inhibition of basal
transcription by insulin. Ayala 1999 (PMID 10480625, HepG2)
proposed FKHR for the same region. Yang 2002 (PMID 11779849,
HepG2) finds an AFX variant activating the reporter through these
sequences, repressed by insulin and active PKB. No occupancy, rate
or fold is given.

G6PC1 message came only from the RORA and NCOA2 element of
l07_ncoa2_g6pc. Add the FOXO arm the cell can carry. One available
nuclear FOXO3 of l04_foxo3 binds a supplied response element and
gives it a Pol II completion share. The RNA joins the one existing
G6PC1 message, so decay, translation and ER enzyme stay with their
owners. More enzyme hydrolyses more ER glucose 6-phosphate to
glucose and lumenal phosphate.

Insulin acts here only through the existing FOXO3 routes. YWHAZ
export of l04_foxo3 and the other handling of available FOXO3
lower the pool, so fewer elements are occupied and the message
falls. No insulin stock is read directly. Each occupied element in
turn withholds one FOXO3 from those routes and from the CDKN1A,
catalase and PAX7 inputs. The output is under the same NuRD
exclusion as the RORA arm.

Assumed. One FOXO3 per element absorbs the two adjacent sequences.
A bound FOXO3 is not exported until it leaves at its 2 T
residence. FOXO1, its PGC-1alpha complex and FOXO6 have no stock.
Nuclear FOXO4 exists only as a JNK-marked form and is not assigned
here. These are unknown, not zero.

Conditional on a hepatic nucleus: the element starts at zero and
is supplied as 0.001 U with the RORE. At matched element compare
G6PC1 message and ER hydrolysis at high and low available FOXO3.
Count one FOXO3 and one element per occupied state. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_g6pc_tcf19 as basal, l07_ncoa2_g6pc as gene, transcription as tx
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class IrsBinding(PromoterBinding):
    source = (
        "PMID 16840535. One FOXO3 per effective element. Borrow the "
        "open-dependent 1/(U T) capture and 2 T residence used for "
        "other single-factor promoter contacts."
    )


class IrsOutput(MNTTemplate):
    source = "PMID 16840535, direction only. Borrow the l04_mnt completion share per occupied element."


class IrsExclusion(basal.G6pcSupply):
    source = "Apply the NuRD exclusion fraction of l07_g6pc_tcf19 to this arm as to the RORA arm."


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "g6pc1_irs_vacant", "g6pc1_irs_foxo3",
))
output = IrsOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=gene.message).named("l07b_g6pc1_foxo3_output")
# Available FOXO3 has its one policy in l01_pax7. The occupied state is
# drawn by one component. This control is the only one on this output.
# The vacant element now has a second draw from the FOXO1 arm of
# l04b_g6pc1_foxo1, which PMID 16840535 measures on the same sequences,
# so its one policy is published here with the declaration.
parts: tuple[Component, ...] = (
    IrsBinding(free=foxo3, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_g6pc1_foxo3_binding"),
    RemodelerAccess(pool=vacant).named("l07b_g6pc1_irs_access"),
    output,
    IrsExclusion(supply=output.transcribe, free=basal.vacant, occupied=basal.held,
                 blocked=basal.bound).named("l07b_g6pc1_irs_exclusion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in sites}
