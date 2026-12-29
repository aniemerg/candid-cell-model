"""A TLE1 tetramer takes beta-catenin's place on the LEF1-held MYC slot.

R-HSA-3361751, in Reactome's deactivation of the beta-catenin
transactivating complex: beta-catenin is replaced by repression
complexes at the promoter.

What the cell already has, and what was missing. l04_myc_lef1 puts LEF1
with nuclear beta-catenin on the shared MYC transcription slot of
l12_ncoa5 and transcribes from it, and l07_tle1 holds a TLE1 tetramer
that already occupies the AXIN2 and TBL TCF sites. What no file had was
the exchange itself: nothing took beta-catenin off an occupied Wnt
promoter and put a corepressor there, so the transactivating complex
could only be deactivated by releasing the whole footprint. This file
adds that one step, at the promoter where both partners exist.

Model, and why it conserves everything. One TLE1 tetramer takes the
LEF1:beta-catenin-occupied slot and converts it to a corepressed state,
returning beta-catenin to the free nuclear pool of l09_kdm2a while LEF1
stays on the DNA, which is what a replacement means: the DNA-binding
factor is retained and only the coactivator leaves. The corepressed
state then vacates, returning the slot, LEF1 and the tetramer to their
pools, so re-formation goes back through the existing LefMycContact
rather than through a second assembly path here. Slot, LEF1,
beta-catenin and tetramer are each accounted for in every state.

The reverse exchange is deliberately not written. Beta-catenin
displacing Groucho/TLE is the documented activating direction, and
writing it as its own cycle would spend free beta-catenin here, adding
a draw to a pool several files already share; with the corepressed
state vacating instead, the same net effect is reached through the
existing contact and no second claim on beta-catenin is made. That is a
bookkeeping choice, not a claim that direct displacement does not
happen, and it is the first thing to revisit if the exchange rate
matters.

Rates, borrowed and assumed. One tetramer per occupied slot at the
1/(U T) capture and 2 T residence that l07_tle1 uses at its own TCF
sites and that the rest of this cell uses for nuclear contacts; no
affinity or exchange rate for this promoter was found, and Reactome's
summation for the event does not give one. The corepressed state
vacates at the same 0.5/T, so a corepressed slot lasts as long as a
reader contact. Which repression complex arrives is narrowed to TLE1
because that is the one this cell holds: HDAC, CtBP and the other
complexes the event covers have their own pools or none, and are
unknown here rather than zero.

What another component sees. Each exchange takes one occupied slot out
of the MYC output of l04_myc_lef1, so the LEF1-driven share of MYC
message falls, and it hands one beta-catenin back to the pool that the
CHD8 route of l07_chd8, the GCG enhancer of l11_lcell_gcg and the CCND1
promoter draw, so deactivating one Wnt promoter supplies the others.
Each exchange also withdraws one TLE1 tetramer from the AXIN2 and TBL
TCF sites of l07_tle1, so those lose repression as this one gains it,
under the tetramer's one policy there. The vacated slot returns to the
shared transcription slot pool of l12_ncoa5, which the Wnt loop, the
NICD1 ternary, ATAD2:ESR1, the SMAD:RBL1 repressor and the E2F route
all compete for, so the slot freed here is available to any of them.

Conditional on the inputs that fill the slot: LEF1 and nuclear
beta-catenin are supplied conditionally in their owners and the TLE1
tetramer is its own optional pool, so no exchange happens in the
generic baseline. Compare matched LEF1 and beta-catenin with the
tetramer absent and present, and follow the occupied and corepressed
slot, MYC message, free beta-catenin, and the AXIN2 and TBL sites that
lose the tetramer. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_myc_lef1 as gene, l07_tle1 as corepressor
from runs.contributions.l05_lef1 import lef
from runs.contributions.l09_kdm2a import client as beta
from runs.contributions.l12_ncoa5 import vacant
from runs.nuclear_inventory import cell, nucleus


class CoactivatorReplacement(Component):
    source = (
        "R-HSA-3361751: beta-catenin is replaced by repression complexes "
        "at the promoter. One TLE1 tetramer per occupied slot, with the "
        "DNA-binding LEF1 retained and only beta-catenin released. "
        "Borrow the 1/(U T) capture and 2 T residence l07_tle1 uses at "
        "its own TCF sites; no exchange rate was reported. The "
        "corepressed slot vacates to its parts, so re-formation uses the "
        "existing contact and no second claim is made on beta-catenin."
    )
    occupied: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    corepressed: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    replace = cycle(
        rate=exchange * occupied * tetramer,
        per_cycle=[spend(1, occupied), spend(1, tetramer), form(1, corepressed),
                   form(1, coactivator)],
        publish_extent=True,
    )
    vacate = cycle(
        rate=release * corepressed,
        per_cycle=[spend(1, corepressed), form(1, site), form(1, factor), form(1, tetramer)],
        publish_extent=True,
    )


corepressed = cell.stock(nucleus, "myc_slot_lef1_tle1", U)
# The occupied slot keeps the policy added for this second drawer in
# l04_myc_lef1, and the TLE1 tetramer its own in l07_tle1. Free
# beta-catenin, LEF1 and the shared transcription slot are only formed
# here, so none of them gains a draw. The corepressed state is drawn by
# its own vacating alone.
parts: tuple[Component, ...] = (
    CoactivatorReplacement(occupied=gene.occupied, tetramer=corepressor.tetramer,
                           corepressed=corepressed, coactivator=beta, factor=lef,
                           site=vacant).named("l07_myc_lef1_tle1_exchange"),
)
# No corepressed slot at the start.
start: dict[Stock, Quantity] = {corepressed: 0 * U}
