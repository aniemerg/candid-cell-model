"""TMEM258 holds uncoupled nesprin-1 away from SUN2 at the nuclear envelope.

UPB-P61165-Q8NF91 (UniProtKB 2026_04, P61165 SUBUNIT). PMID 28716842
(Ding 2017, J Cell Biol 216:2827; Drosophila ovarian follicles and
myonuclei). Kuduk, the fly orthologue of TMEM258, is an outer nuclear
membrane protein that associates with LINC complex components in an
evolutionarily conserved manner. Its loss increases the level but
impairs the functioning of the LINC complex, and its overexpression
suppresses nuclear envelope targeting of cytoskeleton-free LINC
complexes. Human TMEM258 expressed in the fly was functional. The
other record PMIDs, 26472760 and 27974209, concern TMEM258 in the
oligosaccharyltransferase and do not test nesprin.

Borrowed from the fly for the human proteins: direction only.
Free TMEM258 of l02_rpn1 reversibly holds one free nesprin-1 set of
l12b_syne1_sun2, which has no motor by construction. Held nesprin-1
cannot couple to anchored SUN2, so fewer cytoskeleton-free envelope
sites form and, through them, fewer kinesin-bearing ones. Less
TMEM258 gives more coupled sites, the measured direction. The
reported loss of LINC function without Kuduk is not reproduced.

Other route that changes: TMEM258 held on nesprin-1 is not free to
pair with RPN1, so a large nesprin-1 pulse slows OST-A assembly. The
fly genetics report a LINC-independent role, consistent with the OST
function, but that competition is a consequence of the assumed 1:1
hold and has not been measured.

Reconcile locations: TMEM258 is listed in membrane and is an ER
protein, nesprin-1 is in the outer nuclear membrane. The outer
nuclear membrane is continuous with the ER, where Kuduk was found.
SYNE1 hepatocyte half-lives (32.703 and 29.393 h, PMID 29449567
Data 2 row 4720) add no loss here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_rpn1 import anchor
from runs.contributions.l12b_syne1_sun2 import nesprin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KashRestraint(Component):
    source = (
        "PMID 28716842, direction only, fly. Assumed: one TMEM258 per "
        "nesprin-1 set, 1/(U T) capture and 2 T residence, and no "
        "coupling to SUN2 while held. Whether the fly effect is "
        "sequestration or removal is not resolved. Sequestration is "
        "the smaller claim and retires nothing. Held TMEM258 is "
        "outside the free-subunit loss of l02_rpn1 until released."
    )
    restraint: Stock = reads_amount(U)
    nesprin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=binding * restraint * nesprin,
                 per_cycle=[spend(1, restraint), spend(1, nesprin), form(1, held)],
                 publish_extent=True)
    free = cycle(rate=off * held,
                 per_cycle=[spend(1, held), form(1, restraint), form(1, nesprin)])


held = cell.stock(cytosol, "tmem258_syne1_set", U)
# Free TMEM258 keeps its policy in l02_rpn1 and free nesprin-1 the one in
# l12b_syne1_sun2. The held pair is drawn by this component alone.
parts: tuple[Component, ...] = (
    KashRestraint(restraint=anchor, nesprin=nesprin, held=held).named("l12b_tmem258_syne1_hold"),
)
# Compare SUN2-coupled nesprin-1 sites, docked kinesin-1 and RPN1:TMEM258
# pairs at equal nesprin-1 as free TMEM258 varies. Count held in the
# TMEM258 and nesprin-1 totals. Both inputs are absent by default.
start: dict[Stock, Quantity] = {held: 0 * U}
