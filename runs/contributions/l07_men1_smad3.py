"""Menin on the SMAD3:SMAD4 trimer strengthens its hold on SERPINE1.

R-HSA-2186643. PMID 11274402 (antisense menin in cultured cells)
found menin bound to Smad3, and loss of menin suppressing
TGF-beta- and Smad3-induced transcription through weaker Smad3/4
binding to DNA at specific regulatory sites. The abstract gives no
numbers and no contact with Smad2 or Smad4, so select the existing
2:1 SMAD3:SMAD4 trimer and leave the SMAD2 pair out.

Menin had no stock. Add nuclear menin with one effective supply and
one first-order loss, balanced at 1 U. That supply absorbs
translation and import. No abundance or half-life for it is in the
hepatocyte tables. Assume one menin per trimer, 1/(U T) contact and
2 T residence. The joint complex takes the shared SERPINE1 slot
with twice the association of the plain trimer. The factor of two
is an assumed, replaceable stand-in for the unmeasured gain in DNA
binding. The promoter choice is borrowed: the paper names no gene.

Compare menin supply on and off at a matched TGFBR1 pulse. Free
trimer is the limiting partner while menin is in excess. Follow
SERPINE1 message and secretion, trimer left for FOXO3 and the
plain promoter contact, and the slot shared with CLOCK and nuclear
SMAD7. Each complex keeps one menin, two SMAD3 with four phosphates
and one SMAD4, on or off the template. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_serpine1 as pai
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import trimer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MeninContact(SkaPairing):
    source = "PMID 11274402 for the Smad3 contact. Assume 1/(U T) encounter and 2 T residence."


menin = cell.stock(nucleus, "available_men1", U)
complex_ = cell.stock(nucleus, "men1_smad3_smad4_trimer", U)
occupied = cell.stock(nucleus, "serpine1_men1_smad3_smad4", U)
parts: tuple[Component, ...] = (
    synthesis(menin, 0.05 * U / T, source="Assume balanced nuclear delivery at unit abundance."),
    degradation(menin, 0.05 / T, source="Assume 20 T free nuclear lifetime. No hours/T map."),
    RemodelerAccess(pool=menin).named("l07_men1_access"),
    MeninContact(first=trimer, second=menin, pair=complex_).named("l07_men1_smad3_contact"),
    RemodelerAccess(pool=complex_).named("l07_men1_smad3_access"),
    pai.PaiSite(free=complex_, vacant=pai.vacant, bound=occupied, opened=ac.opened, closed=ac.closed,
                association=2 / (U * T)).named("l07_serpine1_men1_smad3_contact"),
    pai.PaiOutput(productive=ac.productive, actb=pai.tx.actb_available, aldh2=pai.tx.aldh2_available,
                  available=occupied, message=pai.message).named("l07_serpine1_men1_smad3_output"),
    # Release above and the TGIF1 mask of l04_tgif1, added for R-HSA-2106586,
    # both draw the SMAD-occupied SERPINE1 site. Its one policy sits here
    # with its declaration and start.
    RemodelerAccess(pool=occupied).named("l07_serpine1_men1_smad3_occupied_access"),
)
start: dict[Stock, Quantity] = {menin: 1 * U, complex_: 0 * U, occupied: 0 * U}
