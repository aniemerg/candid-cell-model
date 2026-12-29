"""UP-Q567V2. MPV17L2 joins the two subunits into a vacant monosome.

UniProt Q567V2 (2026_04, read): inner membrane protein "Required for the
assembly and stability of the mitochondrial ribosome", with large
subunit binding (GO:0140978, IDA, PMID 24948607). That study
(Dalla Rosa 2014, human cells; abstract read) concludes that MPV17L2
contributes to mitoribosome biogenesis, "uniting the two subunits to
create the translationally competent monosome", and finds small subunit
proteins trapped in enlarged nucleoids without it.

This cell makes small subunits in l03_mrps10 and large subunits in
l06_mterf4, and l03_gtpbp6 splits a vacant monosome back into them, but
nothing joined free subunits into that vacant pool: the recycling route
ran one way and the vacant pool had no producer. Initiation in
l03_mtif2 and l03_mtif3 starts from the vacant monosome or joins a
large subunit onto a loaded small subunit, so a monosome that was never
made could not be recycled.

Here free MPV17L2 holds a free large subunit, takes one free small
subunit and releases a vacant monosome, keeping the factor. Another
component sees the subunit pools and the monosome pool connect: with
MPV17L2 short, free subunits stay apart, l03_mtif2 has fewer vacant
monosomes to initiate from and GTPBP6 has fewer to recycle, while
joining competes with the mtIF3 route of l03_mtif3, the mt-LSU assembly
step of l03_mtg2 and the leucyl and tyrosyl extensions for the same
free subunits.

Nucleoid localization, the trapping of small subunit proteins and the
stability role are named and not implemented: this cell has no nucleoid
compartment for ribosome assembly. Subunits are conserved: one of each
per monosome, and l03_gtpbp6 returns them. Rates are assumed, since the
study gives none. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gtpbp6 import vacant
from runs.contributions.l03_mrps10 import small
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MonosomeJoining(Component):
    source = (
        "PMID 24948607 for the role and the large subunit binding; it "
        "gives no rate. Assumed: one MPV17L2 per large subunit, capture "
        "at 1/(U T) and a 2 T hold, and joining of a small subunit at "
        "1/(U T), the scales l03_mtif3 and the other matrix ribosome "
        "factors use, so joining is not faster than initiation. The "
        "factor is returned with the monosome and is not counted in it."
    )
    factor: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    monosome: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * factor * large,
                 per_cycle=[spend(1, factor), move(1, large, held)], publish_extent=True)
    drop = cycle(rate=off * held,
                 per_cycle=[move(1, held, large), form(1, factor)])
    join = cycle(rate=joining * held * small,
                 per_cycle=[spend(1, held), spend(1, small), form(1, monosome),
                            form(1, factor)], publish_extent=True)


free = cell.stock(matrix, "free_mpv17l2", U)
held = cell.stock(matrix, "mpv17l2_large_subunit", U)
parts: tuple[Component, ...] = (
    MonosomeJoining(factor=free, large=mature_large, held=held, small=small,
                    monosome=vacant).named("l03b_mpv17l2_monosome_joining"),
    Access(pool=free).named("l03b_free_mpv17l2_access"),
    Access(pool=held).named("l03b_mpv17l2_large_subunit_access"),
    synthesis(free, 0.05 * U / T, source="Assume inner membrane delivery balancing loss at 1 U free factor."),
    degradation(free, 0.05 / T, source="Borrow the 20 T free lifetime of the other matrix ribosome factors."),
)
# Both subunit pools and the vacant monosome keep their owners' policies
# in l03_mrps10, l06_mterf4 and l03_gtpbp6. Illustrative: supply both
# subunits and compare vacant monosomes, initiation and matrix peptide
# output as MPV17L2 varies.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
