"""R-HSA-8848582, AWAT2 esterifies hexadecanol with palmitoyl-CoA to the
wax ester palmityl palmitate. l11_awat2 gives this enzyme its retinol
route and says it reaches free alcohol on the cytosolic ER face;
l10_far1 reduces palmitoyl-CoA to hexadecanol for AGPS, and that
hexadecanol had one fate only, the ether exchange. This is its second.

What limits the step: the hexadecanol that FAR1 makes, now also spent by
AGPS, which gets its single policy with this change; palmitoyl-CoA, the
shared C16 donor that FAR1, the retinol route and the carnitine
shuttle all draw on; and the AWAT2 pool itself, shared with that retinol
route, so wax and retinyl ester compete for one enzyme. How that changes
the next use of the product: an alcohol turned into a wax ester is one
that cannot enter the ether lipid branch, so plasmalogen precursors fall
as wax rises, and the CoA released returns to the free pool.

Palmityl palmitate is a store with no consumer in this cell: no wax
ester hydrolase is implemented, so it accumulates, which is a gap rather
than a zero. The enzyme is counted in one ER pool with no sebaceous
context assumed, and no preference between its alcohol substrates is
inferred, so supplying both splits it by their midpoints alone.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_agps import alcohol
from runs.contributions.l11_awat2 import RetinolAcylation, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WaxEsterSynthesis(RetinolAcylation):
    source = (
        "R-HSA-8848582 with AWAT2 (Q6E213) as catalyst and PMID "
        "15671038, 15220349 and 16106050 among its references, as "
        "recalled and not re-read here: AWAT2, the wax synthase of the "
        "DGAT2 family, esterifies long-chain fatty alcohols with "
        "acyl-CoA, hexadecanol with palmitoyl-CoA among them. No rate "
        "for this pair is taken from them. Borrowed unchanged from the "
        "retinol route in l11_awat2: 0.25/T maximal turnover at unit "
        "palmitoyl-CoA with a 1 U accessible alcohol midpoint, one "
        "acyl group transferred and one CoA released per ester. "
        "Assumed: the peroxisome-face hexadecanol of l10_far1 reaches "
        "the ER face of this enzyme, as that module assumes for AGPS, "
        "and the same midpoint serves both alcohols, which no "
        "measurement here separates."
    )


# Owned here: the wax ester. The enzyme keeps its owner (l11_awat2),
# hexadecanol keeps l11_agps where its policy is added with this change,
# palmitoyl-CoA keeps l03_bbox1 and free CoA keeps l01_naa80.
product = cell.stock(cytosol, "palmityl_palmitate", U)
parts: tuple[Component, ...] = (
    WaxEsterSynthesis(enzyme=enzyme, alcohol=alcohol, acyl=acyl_c, product=product,
                      released=coa).named("l06_awat2_wax_ester_synthesis"),
    Access(pool=product).named("l06_palmityl_palmitate_access"),
)
start: dict[Stock, Quantity] = {product: 0 * U}
