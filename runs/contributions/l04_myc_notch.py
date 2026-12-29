"""The MAML1 NOTCH1 coactivator complex occupies the MYC slot.

Reactome R-HSA-4396371 (release 99, nucleoplasm): the NOTCH1
coactivator complex binds the MYC promoter. Palomero et al. 2006
(Proc Natl Acad Sci USA 103:18261, PMID 17114293): NOTCH1 occupies
the MYC promoter and directly raises MYC expression. The evidence is
from T-lymphoid cell lines. Only the direct promoter contact is
transferred, to a normal Notch-responsive cell. No fold change,
occupancy or rate is taken.

Already present. The MYC gene is one 0.001 U transcription slot
(l12_ncoa5) shared by the ESR1:NCOA5 contact, the Wnt enhancer loop
(l07_tcf7l2_myc) and RUNX1T1. Its message joins the HuR-accessible
MYC pool of l06_elavl1, which owns translation. MYC protein pairs
with MAX at the MIR9-3, NCL and ODC1 sites and is retired through
SCF-FBXW7, the same ligase that takes NICD1.

What changes. One MAML1 ternary of l05_notch3 docks on a vacant MYC
slot and the occupied slot templates MYC message. Released NICD1 now
raises MYC message and, through existing routes, MYC translation and
MYC:MAX target occupancy. The slot is the limiting partner: a docked
ternary excludes the estrogen and Wnt contacts for its residence,
and the ternary is withheld from NOTCH3, HES1, HEY1 and HES5. Count
each docked unit once in NICD1, RBPJ, MAML1 and MYC slot totals.

Assumed. The contact values of the other single-site promoters and
the slot's existing output weight. The distal enhancer through which
NOTCH1 mainly acts in lymphoid cells is not separated from the slot.
MAML2, MAML3 and MAMLD1 are not resolved here and are unknown, not
zero. Silent without released NICD1 and MAML1. No tested behavior is
claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l05_notch3 as n, transcription as tx
from runs.contributions.l07_maml2 import HesContact
from runs.contributions.l12_ncoa5 import MycOutput, message, vacant
from runs.nuclear_inventory import cell, nucleus


class MycNotchContact(HesContact):
    source = (
        "R-HSA-4396371, PMID 17114293. One ternary per MYC slot. Borrow "
        "the 1/(U T) binding and 2 T residence used at NOTCH3, HES1 and "
        "HEY1. Leaving returns the intact ternary and a vacant slot."
    )


class NotchMycOutput(MycOutput):
    source = (
        "PMID 17114293, direction only. Keep the l12_ncoa5 slot weight, "
        "a 0.001 U background Pol II allocation, and its rapid export "
        "to the HuR-accessible MYC message pool."
    )


docked = cell.stock(nucleus, "myc_slot_nicd1_rbpj_maml1", U)
# The slot has its one policy in l07_tcf7l2_myc and the ternary in
# l05_notch3. Only release draws the docked state.
parts: tuple[Component, ...] = (
    MycNotchContact(scaffold=vacant, partner=n.complexed, assembled=docked).named("l04_myc_notch_contact"),
    NotchMycOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=docked, message=message).named("l04_myc_notch_output"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
