"""GP-Q9BXW6-0090120. ORP1L contacts carry late endosomal cholesterol to the ER.

PMID 19564404 (2009, abstract read) shows ORP1L sensing late endosomal
cholesterol and forming ER contacts through VAP. PMID 28564600 (2017,
abstract read, HeLa and HEK293) shows the transfer. Without ORP1L,
esterification of cholesterol falls to the level of NPC1-null cells and
sterol synthesis rises. Delivery needed the sterol, PI4P and VAP binding
sites of ORP1L, and NPC1.

l11_osbpl1a built the VAPA-ORP1L-RILP-RAB7 contact without moving sterol,
and NPC1 export in l11_msr1 went straight to the ER. NPC1 now fills the
limiting membrane pool of l11_stard3. The ORP1L contact exchanges that
pool with ER cholesterol, which SOAT1 esterifies and which the SCAP and
ORP2 steps read. STARD3 contacts remain the slower path.

Give a modified LDL pulse with RAB7-GTP and vary the RILP-ORP1L scaffold.
Compare ER sterol, esterification and limiting membrane sterol. No LDL
sterol and no scaffold are present at the start, so the default cell is
unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l11_osbpl1a import contact
from runs.contributions.l11_stard3 import SterolContact, late


class OrpTransfer(SterolContact):
    source = (
        "PMID 28564600 for ORP1L-dependent delivery. Assume passive exchange "
        "with equal capacities, so the net direction follows NPC1 filling. "
        "Borrow the 0.5/(U T) formerly used in l11_msr1 for transport on to "
        "the ER. No rate was read. PI4P binding is taken as satisfied and "
        "any PI4P movement is unresolved. The low-sterol preference of the "
        "contact is kept from l11_osbpl1a and works against transfer at "
        "high ER sterol."
    )


# Both sterol pools keep the policies of l11_stard3 and l10_sult2b1. The contact is only read.
parts: tuple[Component, ...] = (
    OrpTransfer(complex=contact, er=cholesterol, late=late,
                exchange=0.5 / (U * T)).named("l09_orp1l_sterol_exchange"),
)
start: dict[Stock, Quantity] = {}
