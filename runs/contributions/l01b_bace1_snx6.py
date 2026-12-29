"""UPB-P56817-Q9UNH7. SNX6 sorting units divert endosomal BACE1.

PMID 20354142 (Okada et al. 2010, FASEB J 24:2783-2794; in-cell
cross-linking and tandem affinity purification, then RNA interference
in cultured cells) found SNX6 associated with BACE1. Lowering SNX6
raised steady-state BACE1, sAPPbeta release, cell-associated C99 and
secreted amyloid-beta, and increased retrograde movement of BACE1 in
the endocytic pathway. The paper reports no binding constant, rate or
stoichiometry, and does not resolve how SNX6 lowers BACE1.

Model the measured direction with the least new structure. An
endosomal SNX1:SNX6 unit (l12_dctn1 nexin, assembled in l01_snx6)
captures one mature endomembrane BACE1 (l09_bace1 active). Captured
enzyme is outside the APP substrate pool, so less sAPPbeta and C99
form and less gamma-secretase is occupied by C99. Captured enzyme
either escapes or moves on to the lysosomal BACE1 pool that BIN1
sorting already feeds (l06_bin1 delivered, cleared there at 0.5/T).
Assumed, not measured: that the complex contains the heterodimer
rather than SNX6 alone, the 1:1 count, and the lysosomal fate. The
fate is chosen because it is the existing loss route and reproduces
lower BACE1 with more SNX6. It is replaceable by a resolved route.

The same units serve VPS26B cargo return on dynein (l12_dctn1), so
BACE1 and that cargo now compete for them, and SNX6 and BIN1 compete
for free BACE1. All inputs are optional pulses. With no SNX1:SNX6
units this adds nothing. Hepatocyte SNX6 totals near 52100 copies per
cell (PMID 35579278) and half-lives of 124.397 and 133.463 h (PMID
29449567) are whole-cell values and set no local amount or rate here.
Count one BACE1 in the held state, and one SNX1 and one SNX6 with it.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_bin1 import EndosomalSorting, delivered
from runs.contributions.l09_bace1 import active
from runs.contributions.l12_dctn1 import nexin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NexinDiversion(EndosomalSorting):
    source = (
        "PMID 20354142 gives direction only. Borrow the l06_bin1 BIN1 "
        "sorting scales unchanged so the two routes differ by adaptor "
        "supply alone: 1/(U T) capture at unit partners, 0.5/T escape "
        "and 1/T onward transit. The unit is returned on escape and on "
        "delivery. All three values are illustrative."
    )


held = cell.stock(cytosol, "snx1_snx6_sorted_bace1", U)
parts: tuple[Component, ...] = (
    NexinDiversion(adaptor=nexin, cargo=active, sorting=held,
                   delivered=delivered).named("l01b_bace1_snx6_diversion"),
)
# Compare sAPPbeta, C99 and total BACE1 across SNX1:SNX6 supply at matched
# APP and BACE1 input, and VPS26B cargo return at matched units with and
# without BACE1. Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {held: 0 * U}
