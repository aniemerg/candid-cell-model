"""Q9NXC5 MIOS. The four-copy subunit that builds the WDR24:MIOS core
of a GATOR2 cage.

PMID 35831510 (Valenstein 2022, human cryo-EM): each cage holds four
MIOS and two WDR24 on SEH1L, beside two WDR59 with SEC13. PMID
23723238 (Bar-Peled 2013, human cells): GATOR2 subunits including
MIOS are needed for amino acid signaling to mTORC1. l05_wdr59 takes
a preformed WDR24:MIOS core as an optional pulse. This resolves MIOS
as the input to that core, so MIOS supply can limit new cages.

Measured (primary human hepatocyte totals, median of three, PMID
35579278 EV2 Tab3 row 9581, all compartments): MIOS 71900 copies per
cell, about 17970 cage equivalents at four per cage, against about
4070 for WDR59. That ratio sets the relative supply stated below,
not U. WDR24 has no estimate.

Recruited partner: WDR24 joins MIOS to give one core. Second step:
cores meet WDR59 pairs in l05_wdr59, sets become cages in l08_seh1l
and CASTOR-free cages scale Rag reloading in l08_castor1. At equal
WDR59, SEH1L and SEC13 vary MIOS supply and compare cores, cages and
Rag-GTP. One unit of MIOS here is four copies, one cage equivalent.

Assumed: WDR24 is not limiting and has no stock, so the 0.5/T core
formation absorbs its encounter with MIOS and its folding. Free MIOS
lives 20 T, and is stable once in a core. Supply is off by default,
like the core pulse, so nothing accumulates without SEH1L. For a
hepatocyte-like cohort supply MIOS at 4.4 times the WDR59 rate and
leave the direct core pulse of l05_wdr59 at zero, since the two are
alternative sources of the same cores. CASTOR1 contacts GATOR2
through MIOS. That binding stays with the assembled cage in
l08_castor1 and is not repeated here.
Illustrative, not a prediction. Implemented and parse-checked only.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_wdr59 import core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreFormation(Component):
    source = (
        "PMID 35831510 stoichiometry, four MIOS with two WDR24 per "
        "core. Assumed first-order in MIOS at 0.5/T with WDR24 in "
        "excess, no release, collapsing the four additions into one."
    )
    mios: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    joining = parameter(0.5 / T, nonnegative=True)
    form_core = flow(source=mios, target=core, rate=joining * mios, publish_total=True)


# Owned here: free MIOS in cage equivalents. The core keeps its owner
# (l05_wdr59), its policy and its own optional pulse and loss.
mios = cell.stock(cytosol, "free_mios_quads", U)
parts: tuple[Component, ...] = (
    CoreFormation(mios=mios, core=core).named("l06_mios_core_formation"),
    # Core formation and first-order loss both draw on free MIOS.
    Access(pool=mios).named("l06_free_mios_access"),
    synthesis(mios, 0 * U / T, source=(
        "Optional MIOS supply, no Translation exists. Abundance in U "
        "unknown, not zero. Hepatocyte-like ratio is 4.4 times WDR59."
    )),
    degradation(mios, 0.05 / T, source="Assume 20 T free lifetime, as for WDR59 pairs."),
)
start: dict[Stock, Quantity] = {mios: 0 * U}
