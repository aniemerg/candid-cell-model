"""R-HSA-482804, the GDP arm. NME4 recharges displaced GDP to GTP.

The event, (d)NDP + ATP <=> (d)NTP + ADP by NME4, is already in the cell:
l03_nme4 charges the enzyme's histidine from ATP and passes the phosphate
to dTDP, with an ITP and IDP exchange on the same intermediate. Its
acceptor set left out GDP, which is the gap this fills. Nothing new is
declared: the arm reads the same resting sites and the same
phosphohistidine pool, so it competes with the dTDP and the inosine arms
for one charged enzyme, and the ATP debit stays with the `prime` cycle in
l03_nme4 rather than being counted twice.

Why GDP matters here. Every GEF and translation factor in this cell
displaces GDP into the l10_cyclase pool, and only pyruvate kinase
(l10_pkm) sent any of it back. This gives the displaced GDP a second
route home, one that runs on ATP instead of phosphoenolpyruvate, so the
GTP the small GTPases and elongation factors consume now has a price in
the shared adenylate budget. What limits the step is the charged enzyme:
NME4 is an optional cohort that starts empty in l03_nme4, so with no NME4
pulse this arm is silent, and with one it takes phosphate that would
otherwise have reached dTDP.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_nme4 import active, charged
from runs.contributions.l10_cyclase import gdp, gtp


class GuanylateRecharge(Component):
    source = (
        "Measured: Reactome R-HSA-482804 gives the reaction as (d)NDP plus "
        "ATP to (d)NTP plus ADP with NME4 (O00746) as catalyst group, so "
        "GDP is inside the event's own (d)NDP set, not an extension of it. "
        "Milon et al. 2000 J Biol Chem 275:14264 (PMID 10799505) "
        "established the nm23-H4 product as a mitochondrial nucleoside "
        "diphosphate kinase, and PMID 18635542, cited by l03_nme4, places "
        "the hexamer on the inner membrane facing the intermembrane space. "
        "Borrowed: the resting-site and phosphohistidine stocks, the "
        "optional NME4 supply and its loss, and the 2/(U T) coefficient, "
        "all from l03_nme4, which already applies that one coefficient to "
        "dTDP and to both inosine directions. The ping-pong form is its "
        "form: the phosphate arrives on the enzyme from ATP there and "
        "leaves to the acceptor here, so the enzyme is retained and one ADP "
        "is already accounted for per phosphate moved. "
        "Assumed: that GDP gets the same coefficient rather than a measured "
        "preference. Schaertl et al. 1998 J Biol Chem 273:5662 (PMID "
        "9488696), transient kinetic analysis of human nucleoside "
        "diphosphate kinase, is the event's reference for relative "
        "specificity among (d)NDPs; no constant from it is transferred "
        "here, so an equal coefficient is the neutral reading and should be "
        "replaced once a relative rate for GDP against dTDP is taken from "
        "it. Also assumed, following l03_nme4: rapid exchange of the "
        "intermembrane-space acceptor site with the cytosolic nucleotide "
        "pools through outer membrane pores, and implicit Mg."
    )
    resting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    rate_constant = parameter(2 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=rate_constant * charged * acceptor,
        per_cycle=[move(1, charged, resting), move(1, acceptor, product)],
        publish_extent=True,
    )


# No new stock and no new turnover: the NME4 cohort keeps one owner in
# l03_nme4, which also holds the policies for the resting and charged pools.
# The free GDP this arm spends had no allocation policy at all; it now has one
# in its owner l10_cyclase, where it is declared. GTP is only formed here and
# keeps its policy there too. One phosphate moves per cycle and the enzyme
# returns to its resting form, so phosphates are counted once.
parts: tuple[Component, ...] = (
    GuanylateRecharge(resting=active, charged=charged, acceptor=gdp,
                      product=gtp).named("l10_nme4_gdp_transfer"),
)
start: dict[Stock, Quantity] = {}
