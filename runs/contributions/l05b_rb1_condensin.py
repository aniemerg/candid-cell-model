"""R-HSA-2172666. RB1 binds condensin II, and both partners are already
spoken for elsewhere in this cell.

Both sides of this contact exist here and were unconnected.
l07_condensin_ii holds the preassembled SMC2/SMC4/NCAPH2/NCAPD3/NCAPG2
complex and docks it on H4K20me1 tails during a mitotic pulse;
l07_e2f holds available RB1, which the promoter masking there, the
soluble E2F3:DP1 complex in l06_rb1_e2f, TRIP230 and the RUNX2 pairings
all draw on. This adds the reaction between them and counts the state it
creates.

Evidence, with its species caveat. Longworth and colleagues (PMID
18367646) showed the conserved interaction between the retinoblastoma
protein and the condensin II subunit CAP-D3 and its role in chromatin
condensation, with the detailed genetics in Drosophila RBF1 and dCAP-D3
and the interaction shown for the human proteins; later work (PMID
23498719, with PMID 20551166 and PMID 18211953) ties an
RB1-E2F1-condensin II association to chromosome stability. So the
contact is supported for human RB1 and the NCAPD3-containing complex,
while the quantitative detail is not: no affinity, stoichiometry or
residence time for the human pair was found. One RB1 per complex is
assumed, and the rates are borrowed from the contact in
l07_condensin_ii, its 1/(U T) association and 2 T residence, so the two
fates of a condensin II unit are placed on one scale rather than
distinguished by numbers nobody measured.

Conditional on the same cell state. The dock in l07_condensin_ii is
gated by the mitotic flag of l07_mis18, and this contact reads the same
flag, so with mitotic at zero there is no RB1-condensin complex either.
Nothing here asserts a contact outside the mitotic pulse.

Which free partner becomes limiting, and what sees it. Both, and each
has its own competitors already in the cell. Free condensin II starts at
0.5 U there against the L3MBTL1 competition for the same marked tails,
so a unit held by RB1 is a unit not on an H4K20me1 tail: the docking
reaction in l07_condensin_ii sees it directly. Free RB1 is the scarcer
and more contested of the two, shared with promoter masking in l07_e2f,
the soluble E2F3:DP1 complex in l06_rb1_e2f, TRIP230 and the RUNX2
pairings, all under the one allocation policy l07_e2f holds for it; so
forming this complex in mitosis withdraws RB1 from E2F control, and
those reactions see that.

What is deliberately not claimed. In the cell the RB1 contact is thought
to help put condensin II on chromatin rather than to hold it away, so
counting the bound unit outside the docked state is the conservative
reading, not a resolved hand-off: whether this state is a competitor or
an intermediate on the way to loading is open, and no condensation,
localization or chromosome-stability outcome is modeled. The complex is
counted and material is conserved; it is given no effect of its own.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_condensin_ii import free as condensin
from runs.contributions.l07_e2f import rb1
from runs.contributions.l07_mis18 import renewal
from runs.nuclear_inventory import cell, nucleus


class Rb1CondensinContact(Component):
    source = (
        "R-HSA-2172666 with PMID 18367646: the conserved retinoblastoma "
        "protein contact with the CAP-D3 subunit of condensin II. "
        "Borrowed from l07_condensin_ii: 1/(U T) association, 0.5/T "
        "release for a 2 T residence, and the mitotic gate of l07_mis18, "
        "so this contact exists only in the same pulse as the H4K20me1 "
        "dock. Assumed: one RB1 per preassembled complex, and that the "
        "borrowed single-contact rates apply here; no affinity or "
        "residence time for the human pair was found. Reversible, with "
        "both partners returned intact on release, so RB1 and condensin "
        "II totals are each conserved across free and bound states."
    )
    protein: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    engage = cycle(
        rate=renewal.mitotic * on * protein * complex,
        per_cycle=[spend(1, protein), spend(1, complex), form(1, bound)],
        publish_extent=True,
    )
    separate = cycle(
        rate=off * bound,
        per_cycle=[spend(1, bound), form(1, protein), form(1, complex)],
    )


# Declared and owned here: only the complex. Available RB1 keeps its
# owner (l07_e2f, which holds the one allocation policy for it) and the
# free condensin II cohort l07_condensin_ii, whose file now carries the
# policy for the two components that draw on it. Nothing draws on the
# pool declared here, so it needs no policy.
bound = cell.stock(nucleus, "rb1_condensin_ii", U)
parts: tuple[Component, ...] = (
    Rb1CondensinContact(protein=rb1, complex=condensin, bound=bound,
                        ).named("l05b_rb1_condensin_ii_contact"),
)
# Quiet unless the mitotic flag is raised. With it raised, compare
# available RB1 high or low at the same 0.5 U condensin II: more RB1
# moves condensin units out of the H4K20me1 dock, and the RB1 spent here
# is RB1 the E2F reactions do not get. Illustrative, since the contact
# rates are borrowed and the complex is given no effect of its own.
start: dict[Stock, Quantity] = {bound: 0 * U}
