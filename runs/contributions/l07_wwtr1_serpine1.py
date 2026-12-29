"""TAZ-retained SMAD2:SMAD4 on the SERPINE1 promoter.

R-HSA-9736959. PMID 18568018 (human embryonic stem cells) reports
that TAZ binds heteromeric Smad2/3-4 complexes after TGF-beta, that
the complexes fail to accumulate in the nucleus without it, and that
TAZ is recruited to TGF-beta response elements. The abstract names
no gene. SERPINE1 as the element is the Reactome reading. No rate or
occupancy is given.

TAZ retention of nuclear SMAD2:SMAD4 is already in l07_wwtr1, with
a reporter slot, and l07_wwtr1_smad7 added the SMAD7 element. Add
only this target. A retained complex binds the shared SERPINE1 slot
of l07_serpine1 with the borrowed contact used by SMAD3:SMAD4 there
and gives the same induced weight. Its message joins the existing
SERPINE1 message, ER entry and secretion. The SMAD3 arm of TAZ is
not assigned.

Conditional on a nuclear TAZ pulse and receptor-activated SMAD2,
both absent by default. Compare SERPINE1 message and secreted PAI-1
bound by vitronectin at matched SMAD2 with and without TAZ. Each
engaged slot withholds one retained complex from the reporter and
SMAD7 elements, and one slot from CLOCK, SMAD3:SMAD4, menin and
nuclear SMAD7. Count one slot, one WWTR1, one SMAD2 with two
phosphates and one SMAD4 per engaged state. No new Pol II weight,
protein supply or loss. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_serpine1 as pai
from runs.contributions.l07_wwtr1 import retained
from runs.nuclear_inventory import cell, nucleus


class TazSmadPaiSite(pai.PaiSite):
    source = "PMID 18568018. One retained complex per slot. Borrow 1/(U T) accessible binding and 2 T dwell."


class TazSmadPaiOutput(pai.PaiOutput):
    source = "Assume the weight of the SMAD3-induced state, with rapid export."


engaged = cell.stock(nucleus, "serpine1_wwtr1_smad2_smad4", U)
# The retained complex and the slot each have one policy with their owners
# (l07_wwtr1 and l07_smad7_pai). The engaged state is drawn only by its release.
parts: tuple[Component, ...] = (
    TazSmadPaiSite(free=retained, vacant=pai.vacant, bound=engaged, opened=ac.opened,
                   closed=ac.closed).named("l07_serpine1_wwtr1_binding"),
    TazSmadPaiOutput(productive=ac.productive, actb=pai.tx.actb_available, aldh2=pai.tx.aldh2_available,
                     available=engaged, message=pai.message).named("l07_serpine1_wwtr1_output"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
