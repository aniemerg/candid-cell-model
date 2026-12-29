"""R-HSA-379432. The b(0,+) exchanger takes arginine and lysine, not only cystine.

The record gives one transporter, SLC7A9 with SLC3A1, and three inward
substrates against one outward: L-arginine, cystine and L-lysine
exchanged for L-leucine. l11_rbat builds the heterodimer, its assembly
from unpaired light and heavy chains, its surface loss and the cystine
leg with leucine as the counter-substrate, and it says in its own words
that it extends the cation-for-neutral one-to-one ratio to that pair.
The two cationic substrates the ratio was named for were never added.
They are added here on the same assembled surface pool.

Evidence by kind. Measured: PMID 11318953, the record's reference, and
the UniProt function of SLC3A1 that l11_rbat already cites, give this
transporter extracellular cationic amino acids and cystine against
intracellular neutral amino acids, which is the one-to-one
cation-for-neutral exchange used here; PMC7159911, the human
b(0,+)AT-rBAT cryo-EM structure behind l11_rbat, gives the paired units
that the surface pool counts. Borrowed: every rate. The CystineExchange
class of l11_rbat is instantiated unchanged for each cation, so both
legs keep its 0.5/(U U T) synthetic LAT2-derived turnover, its short
inward drive and its leucine counter-substrate returning to the same
external pool that LAT2 and LAT3 draw. Assumed: equal turnover for
arginine, lysine and cystine, which the record does not distinguish and
no affinity here separates; and that the three inward substrates do not
compete for the site, since each leg is first order in its own bath pool
and they share only the surface amount. One unit of this transporter can
therefore run all three at once, which overstates it when several baths
are loaded. Unknown, not zero: no Km, no direction preference between
the cations, and no membrane potential term for moving a net charge
inward, which the record also leaves out.

What changes and who sees it. Each leg lowers its bath pool and the
cytosolic leucine pool together while raising the cytosolic cation and
the external leucine pool, one for one in both pairs, so the source and
the destination of each pair move against each other and the
counter-substrate moves with the cation in the opposite direction. The
external arginine pool is l08_cat1's, so this exchange now competes with
CAT1 facilitated uptake for it; that pool had no allocation policy while
CAT1 spent it, so one is added at its declaration there, beside the ones
its lysine and ornithine baths already have. The external lysine pool is
the l03_btd one, which already carries its policy. Cytosolic leucine is
l11_lat2's and carries its policy there, and it is the same pool LAT3
moves in l05_lat3 and the one the elongation legs consume, so running
these legs withdraws leucine from them: that is the cost of the exchange
and the reason the counter-substrate matters.

What uses the delivered cargo. Cytosolic arginine is l06_arg1's, where
arginase splits it to ornithine and urea and the nitric oxide and
creatine routes draw the same pool; cytosolic lysine is the l03_slc25a29
pool, which that carrier takes to the matrix for the AASS saccharopine
route of l03_aass, and which l09_ppt1 and the translation legs also
count. So a bath pulse of either cation reaches a distinct downstream
route, and both are paid for in leucine.

Not included. Any of the other neutral amino acids that can serve as the
outward substrate, the apical epithelial context that makes this
transporter's loss cystinuria, and reduction of the imported cystine,
which l11_rbat also leaves to a separate step.

Compare cytosolic arginine, lysine, cystine and leucine, and external
leucine, at matched assembled transporter as each bath is loaded in
turn, and against CAT1 present and absent for the arginine leg. Count
each cation across bath and cytosol, and one leucine returned per cation
taken in. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l08_cat1 import bath as arginine_out, lys_out
from runs.contributions.l11_lat2 import leucine, outside_leu
from runs.contributions.l11_rbat import CystineExchange, surface


# No new stock: the assembled transporter, both bath pools, both
# cytosolic pools and the leucine counter-substrate are all declared
# elsewhere, so this file declares nothing and starts nothing.
parts: tuple[Component, ...] = (
    CystineExchange(surface=surface, outside=arginine_out, inside=arginine, neutral=leucine,
                    returned=outside_leu).named("l08b_rbat_arginine_exchange"),
    CystineExchange(surface=surface, outside=lys_out, inside=lys_c, neutral=leucine,
                    returned=outside_leu).named("l08b_rbat_lysine_exchange"),
)
start: dict[Stock, Quantity] = {}
