"""UP-P17568. NDUFB7 folds on CHCHD4 and then completes the distal set.

UniProt P17568 (2026_04, read): NDUFB7 is an accessory subunit of
complex I in the inner membrane and intermembrane space, part of the
respiratory chain complex I (GO:0045271, IDA, PMID 12611891), with
complex I activity requiring it (GO:0008137, IMP, PMID 33502047). As a
twin CX9C protein of the intermembrane space it belongs to the same
oxidative folding route as NDUFB10, which l02_ndufb10 runs on the
CHCHD4 relay of l02_gfer, and which l02_cox19 reuses.

This subunit was missing. Here an incoming reduced chain forms its two
disulfides on oxidized CHCHD4, two separate encounters as for NDUFB10,
leaving reduced relay for GFER to reoxidize. The folded chain then
joins the distal membrane-arm set that already holds NDUFB6 in
l03_ndufb6, and only then does the set reach the MT-ND5 allocation of
l03_mtnd5.

So the cargo enters the shared inventory as a reduced IMS chain that
takes oxidizing equivalents from the relay NDUFB10, COX19 and the small
TIMs compete for, and leaves it as a committed subunit of a distal set.
Another component sees complex I supply, and so NADH oxidation and
proton drive in l10_complex_i, wait on NDUFB7 as well as NDUFB6, while
a large incoming cohort holds the relay oxidized and slows the folding
of those other clients.

The incoming chain has no import route or supply here and starts empty,
so the default cell is unchanged: the comparison is to pulse it. Which
cysteine pair forms first is unresolved, as l02_ndufb10 records for its
own client. Chains are conserved across the incoming, mixed, singly
bridged and folded forms and the committed set. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l02_ndufb10 import B10Incorporation, B10Oxidation
from runs.contributions.l03_mtnd5 import partners
from runs.contributions.l03_ndufb6 import before_b7
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class B7Oxidation(B10Oxidation):
    source = (
        "Borrow the l02_ndufb10 relay encounter of 1/(U T) and the 1 T "
        "mixed disulfide for this twin CX9C client, two bridges in two "
        "encounters. No rate is reported for NDUFB7 itself."
    )


class B7Incorporation(B10Incorporation):
    source = (
        "One folded NDUFB7 per distal set that already holds NDUFB6, at "
        "the 1/(U T) association the other complex I subunits use here. "
        "The order relative to NDUFB6 is bookkeeping, not a measured "
        "assembly sequence."
    )


incoming, first, one, second, two = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "ims_incoming_ndufb7", "ims_chchd4_ndufb7_first", "ims_ndufb7_one_ss",
        "ims_chchd4_ndufb7_second", "ims_ndufb7_two_ss",
    )
)
parts: tuple[Component, ...] = (
    B7Oxidation(client=incoming, ox=oxidized, mixed=first, folded=one,
                red=reduced).named("l03b_ndufb7_first"),
    B7Oxidation(client=one, ox=oxidized, mixed=second, folded=two,
                red=reduced).named("l03b_ndufb7_second"),
    B7Incorporation(mature=two, partners=before_b7,
                    pending=partners).named("l03b_ndufb7_incorporation"),
    Access(pool=incoming).named("l03b_incoming_ndufb7_access"),
    Access(pool=one).named("l03b_ndufb7_one_ss_access"),
    Access(pool=two).named("l03b_ndufb7_two_ss_access"),
    # Niu PMID 35579278 EV2 Tab3 row 3653: 1.74e5 copies per hepatocyte,
    # total protein, mostly assembled, not mapped to U.
    synthesis(incoming, 0 * U / T, source="Optional incoming reduced NDUFB7 cohort."),
    degradation(incoming, 0.05 / T, source="Borrow the 20 T free lifetime used for unassembled IMS chains."),
)
# The relay, the distal sets and the MT-ND5 allocation keep their
# owners' policies in l02_gfer, l03_ndufb6 and l03_mtnd5. Illustrative:
# pulse incoming NDUFB7 with NDUFB6 present and compare committed sets
# and NDUFB10 folding.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
