"""Q6PJI9 WDR59. The scarce subunit that completes GATOR2 partner
sets before cage assembly.

PMID 35831510 (Valenstein et al., Nature 2022, human cryo-EM): each
GATOR2 cage holds two WDR59, each paired with SEC13, beside two WDR24
and four MIOS on SEH1L. PMID 23723238 (Bar-Peled et al., Science
2013, human cells): depleting GATOR2 subunits including WDR59 lowers
amino acid signaling to mTORC1. l08_seh1l assembles cages from a
single preformed WDR24:MIOS:WDR59 set. This resolves WDR59 as its
own input to that set, so its supply can limit new cages.

Measured (primary human hepatocyte totals, median of three, PMID
35579278 EV2 Tab3, diploid ruler, all compartments): WDR59 8138, MIOS
71889, SEH1L 171889 and SEC13 618862 copies per cell. Per cage
stoichiometry that is about 4070 cage equivalents of WDR59 against
17970 of MIOS and more of the others, so WDR59 is the limiting
subunit there by about 4.4 fold. WDR24 has no estimate. These totals
set the relative supply stated below, not U.

Recruited partner: one WDR24:MIOS core per WDR59 pair, giving one
partner set for l08_seh1l. Second step: completed cages join the
CASTOR-free GATOR2 that scales Rag reloading in l08_castor1. At
equal SEH1L, SEC13 and core input vary WDR59 supply and compare new
cages and Rag-GTP. One unit of WDR59 here is a pair, one core is two
WDR24 with four MIOS. SEC13 is debited once, at cage assembly.

Assumed: 1/(U T) joining, sets stable until cage assembly, 20 T free
lifetimes, and a standing WDR59 supply of 0.01 U/T. For a
hepatocyte-like cohort supply cores at 4.4 times that. Core supply is
off by default so sets do not accumulate without SEH1L. Any distinct
role of the WDR59 propellers toward GATOR1 is not modeled.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_seh1l import cages
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SetCompletion(Component):
    source = (
        "PMID 35831510 stoichiometry. Assumed unit-input joining with "
        "no release, collapsing the two WDR59 additions into one."
    )
    core: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=joining * core * pair,
                     per_cycle=[spend(1, core), spend(1, pair), form(1, sets)],
                     publish_extent=True)


wdr59 = cell.stock(cytosol, "free_wdr59_pairs", U)
core = cell.stock(cytosol, "wdr24_mios_core_sets", U)
parts: tuple[Component, ...] = (
    SetCompletion(core=core, pair=wdr59, sets=cages).named("l05_wdr59_set_completion"),
    # Joining and first-order loss draw on each free input.
    Access(pool=wdr59).named("l05_free_wdr59_access"),
    Access(pool=core).named("l05_wdr24_mios_core_access"),
    synthesis(wdr59, 0.01 * U / T, source=(
        "Assumed standing supply, no Translation exists. Kept low "
        "against the 1 U GATOR2 reference, following the measured "
        "scarcity of WDR59 among cage subunits."
    )),
    degradation(wdr59, 0.05 / T, source="Assume 20 T free lifetime, stable once in a set."),
    synthesis(core, 0 * U / T, source=(
        "Optional core cohort, no Translation exists for WDR24 or MIOS "
        "here. Abundance unknown, not zero."
    )),
    degradation(core, 0.05 / T, source="Assume 20 T free lifetime, as for WDR59 pairs."),
)
# WDR59 pairs at their supply balance, 0.01 U/T over 0.05/T.
start: dict[Stock, Quantity] = {wdr59: 0.2 * U, core: 0 * U}
