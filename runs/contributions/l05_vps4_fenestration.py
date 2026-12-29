"""R-HSA-9668389. VPS4 binds the ESCRT-III assembly at a nuclear
envelope fenestration, so the ATPase is held there and is the
partner that runs short.

Olmos et al., Nature 522:236 (2015), PMID 26040712, human cells:
ESCRT-III reforms and seals the nuclear envelope at mitotic exit and
VPS4 acts at those sites, with CHMP7 and LEM2 marking them. The
event names a bound VPS4:ESCRT-III complex at the fenestration, not
a reaction the ATPase only catalyzes from solution.

What the cell had: l09_chmp7 closes a severed opening by reading
active VPS4A in the rate of its lumped `close` cycle and never
spending it, so an envelope full of fenestrations costs the cell no
ATPase. Every other user reads it the same way, including the
endosomal recycling of l11_vps4a and phagophore closure of
l09_phagophore, so until now nothing competed for VPS4A at all.

Step added: one active VPS4A of l11_vps4a binds one severed,
ESCRT-occupied opening, reversibly. The bound complex then spends
one ATP, seals the site and releases the ATPase, the CHMP7
equivalent and the ESCRT-III patch, the same products and the same
one-ATP cost as the lumped close it replaces. Limiting free partner:
active VPS4A. Competing and downstream reactions that see the
change: endosomal ESCRT-III recycling in l11_vps4a, which needs the
same ATPase to return spent patches to the free pool that VPS25
sorting and MGRN1 delivery draw on, and phagophore closure in
l09_phagophore. Sealing many openings at once now slows both, and
patches held at the envelope are patches the endosomal route cannot
recycle. CHMP7, the patch and the opening count are conserved
exactly as in the lumped route.

Replacing the lumped route: set EnvelopeClosure.turnover to zero in
l09_chmp7 to leave only this resolved route, as l12_ist1_spast asks
for EnvelopeClosure.severing to be zeroed to expose the resolved
IST1 and CC2D1B step, whose cut feeds the same severed opening. With
no comparison wanted the lumped close remains available and the
default cell is unchanged, since both routes start from an empty
cohort.

Absorbed or unresolved: one VPS4A equivalent stands for a hexamer
and one ATP for the many cycles it turns, the l11_vps4a convention.
VTA1, the ATPase-stimulating effect of the ESCRT-III subunits
themselves, and any difference between VPS4A and VPS4B are not
modeled; the nuclear and endosomal ATPase are one pool, which is why
the competition appears. The measured CHMP7 count of 1.95e5 copies
per cell (PMID 35579278, EV2 Tab3 row 7667) and the LEMD2
half-lives of 161.8 and 129.6 h (PMID 29449567, Data 2 row 2397) are
of record; neither sets mitotic recruitment or T, as l09_chmp7 and
l07_lemd2 already note, and the closed-cohort convention of those
files is kept, so no first-order loss is added. Late-anaphase
context. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_chmp7 import (
    adp_c, atp_c, cleared, chmp7, phosphate_c, sealed,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_vps4a import enzyme, free as patch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FenestrationBinding(Component):
    source = (
        "PMID 26040712 and the event's bound VPS4:ESCRT-III complex. "
        "Assume one ATPase equivalent per severed opening. Borrow the "
        "l09_chmp7 unit encounter of 1/(U T) and the 2 T residence of "
        "the l12_ist1_spast motor before escape. The disassembly step "
        "keeps the lumped l09_chmp7 cost of one effective ATP at unit "
        "complex, so the two routes agree at unit ATPase and ATP. "
        "Water and protons buffered."
    )
    opening: Stock = reads_amount(U)
    atpase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sealed: Stock = reads_amount(U)
    chmp7: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * opening * atpase,
                 per_cycle=[spend(1, opening), spend(1, atpase), form(1, bound)])
    leave = cycle(rate=release * bound,
                  per_cycle=[spend(1, bound), form(1, opening), form(1, atpase)])
    disassemble = cycle(rate=turnover * bound * atp,
                        per_cycle=[spend(1, bound), form(1, sealed), form(1, atpase),
                                   form(1, chmp7), form(1, patch), move(1, atp, adp),
                                   form(1, pi)],
                        publish_extent=True)


bound = cell.stock(cytosol, "nuclear_fenestration_vps4a_escrt_iii", U)
parts: tuple[Component, ...] = (
    FenestrationBinding(opening=cleared, atpase=enzyme, bound=bound, sealed=sealed, chmp7=chmp7,
                        patch=patch, atp=atp_c, adp=adp_c,
                        pi=phosphate_c).named("l05_vps4a_fenestration_closure"),
    # The severed opening is now drawn by the lumped close of l09_chmp7
    # and by binding here; the bound complex by escape and disassembly.
    # The policies sit with the drawing file, as in l12_ist1_spast.
    # Active VPS4A had no spender before this one, so it needs none.
    Access(pool=cleared).named("l05_severed_opening_access"),
    Access(pool=bound).named("l05_fenestration_vps4a_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
