"""p125A joins the SEC13-SEC31 outer-coat edge and speeds its completion.

R-HSA-5694316 (Reactome human release 99) is the cytosolic state
SEC31:SEC13:SEC23IP, in COPII-mediated vesicle transport, with SEC31A,
SEC31B, SEC13 and SEC23IP as participants. Its reference PMID 21532587
comes from the packet and is read as data. The supporting result used here
is that p125A, the product of SEC23IP, is part of the mammalian
SEC13/SEC31 subcomplex and that losing it slows ER-to-Golgi transport
(Ong, Tang, Loo, Hong, J Cell Biol 2010 190:331-345, the p125A work the
Reactome state rests on). The effect is reported as a direction, not a
rate.

What this connects. l08_sec13 already partitions a finite free SEC13 pool
between the nuclear pore Y assemblies and the COPII outer coat, completing
one coat edge from one SEC31A dimer set and two SEC13 and adding it to the
shared COPII capacity of l11_copii. That capacity is what every budding
route in this cell draws on, among them SCAP-SREBP exit in l11_insig1,
CALHM1/3 in l08_calhm3, DHH in l02_dhh and the P4-ATPase routes in
l11_cdc50b, l11_atp8b1_cdc50a and l11_atp8b3_cdc50a. SEC23IP was absent, so
the third member of this state had no representation.

What the assembly changes. A p125A-bound edge completes into coat capacity
at twice the rate of a bare edge, so at fixed SEC31A sets and SEC13 the
same subunits yield capacity sooner and every cargo route downstream sees
it. Both participants are accounted at the membrane: free p125A, the edges
it holds, and the free edges beside them. An edge holding p125A is one not
available to the bare completion in l08_sec13, so the two compete for the
same sets, and that pool gets its one allocation policy with this change.
Both completions draw on the same free SEC13, under the single policy
l08_sec13 publishes with that stock, so faster completion here also takes
SEC13 from the nuclear pore route.

Why a facilitating subset and not a required subunit. The measured
abundances say p125A cannot be on every edge: hepatocyte SEC13 is
6.19e+05 and SEC23IP 1.43e+05 copies/cell (PMID 35579278 EV2 Tab3 rows 4743
and 10511), so with two SEC13 per edge there is roughly one p125A for every
two edges that SEC13 could complete. Coding it as a required subunit would
contradict that, and as a facilitator it matches the reported phenotype,
slower transport rather than none.

Counts. One p125A and one SEC31A dimer set in each bound edge, counted in
both balances; completion spends the edge and two SEC13, adds one unit to
the shared capacity and returns p125A. Whether p125A travels with the
assembled coat is not resolved by the source, so returning it is the
conservative choice: it avoids a one-way sink for a protein with no other
fate in this cell, and the capacity pool carries no subunit identity to
hold it in.

Suggested comparison, not run here: at fixed SEC31A sets and SEC13, vary
p125A between 0 and 1 U and follow coat capacity, Golgi arrival for one
cargo route and the nuclear pore Y completions that share SEC13.

Values. Measured: the participant list and cytosolic location of
R-HSA-5694316, and the two abundances above, whole-cell values with no
mapping to U, used only as the ratio argument. Borrowed: 1/(U T)
association and 2 T residence for the edge contact, this cell's common
scale for such contacts; the 0.5/(U U T) edge completion of l08_sec13 and
its one-edge-equivalent normalization, which does not equate an edge with a
vesicle; a 10 T free lifetime as for other free coat proteins. Assumed: a
twofold completion advantage for a p125A-bound edge, since the source gives
a direction and no fold-change, which is the main replaceable number here;
one p125A per edge, no stoichiometry being reported; SEC31A and SEC31B are
not distinguished, following l08_sec13, which counts a SEC31A dimer set;
p125A is returned at completion as above; no role for p125A in ER exit site
organization or in the inner coat is claimed, so those are unknown here
rather than zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l08_sec13 import edge, sec13
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import free as capacity
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P125Edge(Component):
    source = (
        "R-HSA-5694316 with the p125A result that it belongs to the "
        "SEC13/SEC31 subcomplex and that its loss slows ER-to-Golgi "
        "transport. Borrow the l08_sec13 edge completion, 0.5/(U U T) at "
        "two SEC13 per edge, and assume twice that rate for a p125A-bound "
        "edge; the source gives a direction only. Borrow 1/(U T) contact "
        "and 2 T residence. Return p125A at completion, since whether it "
        "travels with the coat is not resolved."
    )
    adaptor: Stock = reads_amount(U)
    edge: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sec13: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * adaptor * edge,
                 per_cycle=[spend(1, adaptor), move(1, edge, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, edge), form(1, adaptor)])
    complete = cycle(rate=completion * bound * sec13 * sec13,
                     per_cycle=[spend(1, bound), spend(2, sec13), form(1, coat),
                                form(1, adaptor)], publish_extent=True)


adaptor = cell.stock(cytosol, "free_sec23ip", U)
bound = cell.stock(cytosol, "sec23ip_sec31a_dimer_coat_sets", U)
parts: tuple[Component, ...] = (
    P125Edge(adaptor=adaptor, edge=edge, bound=bound, sec13=sec13,
             coat=capacity).named("l11_sec23ip_edge_completion"),
    # Release and completion both draw on the bound edge.
    Access(pool=bound).named("sec23ip_edge_access"),
    synthesis(adaptor, 0 * U / T, source="Optional soluble p125A cohort with the coat pulse."),
    degradation(adaptor, 0.1 / T, source="Assume a 10 T free lifetime as for other free coat proteins."),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, bound: 0 * U}

parts = (*parts, *shared_draws(adaptor))
