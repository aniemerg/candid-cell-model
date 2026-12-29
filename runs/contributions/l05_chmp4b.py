"""R-HSA-9668398. CHMP4B is the subunit CHMP7 actually binds, and it
is the partner that becomes limiting at a sealing site.

The event states that CHMP7 binds CHMP4B, which then recruits the
other ESCRT-III subunits. In the cell, l09_chmp7 already builds the
LEM2:CHMP7 ring on a spindle opening and then takes one lumped
"available ESCRT-III patch" of l11_vps4a, so CHMP4B itself is not a
quantity anywhere and cannot be varied or run short. This file
resolves that one step. The rest of the route is unchanged: spastin
severing, the resolved IST1 and CC2D1B arrival of l12_ist1_spast,
and VPS4A-dependent closure all act on the same occupied state.

Olmos et al., Nature 522:236 (2015), PMID 26040712, and Vietri et
al., Nature 522:231 (2015), PMID 26040713, both human cells:
ESCRT-III is needed to reform and seal the nuclear envelope at the
end of mitosis, CHMP7 is the factor that brings ESCRT-III to the
envelope, and CHMP4B is the subunit followed there. Gu et al., PNAS
114:E2166 (2017), PMID 28242692, human cells and fission yeast:
LEM2 recruits CHMP7 for envelope closure. No affinity, rate or copy
number is taken from any of them.

Limiting free partner: soluble CHMP4B. One CHMP4B joins a
LEM2:CHMP7 ring to nucleate it, reversibly; the nucleated ring then
installs one ESCRT-III patch and hands the site on as the occupied
ring the existing severing and closure steps consume. Competing and
downstream reactions that see the change: with CHMP4B short, fewer
rings are nucleated by this route, so fewer sites reach spastin
severing, IST1 and CC2D1B capture and VPS4A closure, and the LEM2
openings and CHMP7 stay tied up in un-nucleated rings instead of
being returned by closure. The lumped patch is shared with
endosomal inward budding (l09_ema) and phagophore closure
(l09_phagophore), so nucleation here still competes with those for
patches.

Bookkeeping: the nucleator is returned to solution when the patch
is installed. The lumped patch of l11_vps4a already stands for an
assembled, CHMP4B-containing polymer, so carrying a second CHMP4B
into the occupied ring would count the same subunit twice. Counting
it as a catalytic nucleator keeps CHMP4B conserved over soluble
plus nucleated rings and leaves the existing patch balance
untouched. CHMP4B is absent from the hepatocyte abundance table
read here, so its standing amount is assumed; the measured CHMP7
count of 1.95e5 copies per cell (PMID 35579278, EV2 Tab3 row 7667)
is of record and does not set mitotic recruitment, as l09_chmp7
already notes.

Replacing the lumped route: l09_chmp7 took its lumped patch through
the same rate constant as ring initiation, so that step could not be
switched off on its own. It now has its own parameter there, with
the same value, so setting EnvelopeClosure.recruitment to zero
leaves only this resolved route, as l12_ist1_spast asks for
EnvelopeClosure.severing to be zeroed to expose the resolved IST1
step. With no CHMP4B supplied the original approximation remains
available and the default cell is unchanged.

Absorbed or unresolved: one CHMP4B equivalent stands for the
nucleating oligomer, whose copy number is not resolved. CHMP4A and
CHMP4C, the order in which the later subunits arrive, and
CHMP4B phosphorylation are not modeled. Late-anaphase context, off
without the CHMP4B supply, with the closed-cohort convention of
l09_chmp7 and l07_lemd2 kept, so no first-order loss is added over
this short pulse. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_chmp7 import occupied, ring
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_vps4a import free as patch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class NucleatorBinding(Component):
    source = (
        "PMID 26040712, PMID 26040713 and the event statement that "
        "CHMP7 binds CHMP4B. Assume one CHMP4B equivalent per ring "
        "and borrow the l09_chmp7 unit encounter of 1/(U T) with the "
        "2 T residence of the l12_ist1_spast motor before escape."
    )
    ring: Stock = reads_amount(U)
    nucleator: Stock = reads_amount(U)
    nucleated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * ring * nucleator,
                 per_cycle=[spend(1, ring), spend(1, nucleator), form(1, nucleated)])
    leave = cycle(rate=release * nucleated,
                  per_cycle=[spend(1, nucleated), form(1, ring), form(1, nucleator)])


class PatchInstallation(Component):
    source = (
        "The event's second half, recruitment of the other ESCRT-III "
        "subunits. Borrow the l09_chmp7 unit encounter of 1/(U T) for "
        "the lumped patch, so the resolved route matches the one it "
        "replaces at unit CHMP4B. The nucleator is returned, since "
        "the installed patch already stands for a CHMP4B-containing "
        "polymer."
    )
    nucleated: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    nucleator: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    install = cycle(rate=association * nucleated * patch,
                    per_cycle=[spend(1, nucleated), spend(1, patch), form(1, nucleator),
                               form(1, occupied)],
                    publish_extent=True)


nucleator = cell.stock(cytosol, "soluble_chmp4b", U)
nucleated = cell.stock(cytosol, "lem2_chmp7_chmp4b_ring", U)
parts: tuple[Component, ...] = (
    NucleatorBinding(ring=ring, nucleator=nucleator, nucleated=nucleated).named("l05_chmp4b_nucleation"),
    PatchInstallation(nucleated=nucleated, patch=patch, nucleator=nucleator,
                      occupied=occupied).named("l05_chmp4b_patch_installation"),
    # The ring is now drawn by the lumped recruitment of l09_chmp7 and by
    # nucleation here; the nucleated ring by escape and installation. The
    # policies sit with the drawing file, as in l12_ist1_spast. Soluble
    # CHMP4B has one draw and needs none. The patch keeps the one policy
    # of l09_ema and VPS4A its own.
    Access(pool=ring).named("l05_lem2_chmp7_ring_access"),
    Access(pool=nucleated).named("l05_chmp4b_ring_access"),
    synthesis(nucleator, 0 * U / T, source=(
        "Optional late-anaphase CHMP4B supply. No Translation makes "
        "it. Left at zero so the default cell keeps the lumped route "
        "of l09_chmp7."
    )),
)
start: dict[Stock, Quantity] = {nucleator: 0 * U, nucleated: 0 * U}
