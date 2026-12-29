"""Q53EV4. Sperm flagellum scenario on the cell's one axonemal spoke
pipeline. At matched headless RS3 vary LRRC23 and compare assembled
RS3 reaching the ARMC2 trains, RS2-RS3 pairs and completed spoke
sets. LRRC23 is built into the RS3 head, one equivalent per spoke,
and stays in every later count of that spoke.

Two kinds of evidence are kept apart. Demonstrated change: without
intact LRRC23 the RS3 head is missing and sperm do not swim, which
is the head-completion step modeled here. Physical interaction only:
binding to a radial spoke head protein, with no activity change
shown, so no separate rate is attached to it.
The direct assembled-RS3 pulse of l01_armc2 is untouched, so the
epithelial cilium case does not depend on LRRC23.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_armc2 import SpokeMatch, third
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rs3HeadCompletion(SpokeMatch):
    source = (
        "PMID 38091523 (truncated LRRC23 in mouse and man, electron "
        "tomography, as recalled, not re-read here) the RS3 head is "
        "absent and sperm are immotile while the rest of the axoneme "
        "is built. PMID 37804054 (GO IMP) LRRC23 is in the sperm "
        "flagellum and needed for motility. No rate or copy number "
        "per spoke is reported. Assumed: one LRRC23 per RS3, joined "
        "before transport at the 1/(U T) matching scale borrowed "
        "from l01_armc2, irreversible, and no transport of headless "
        "RS3. In the mutant the headless stalk still docks. That "
        "stalk-only state is not represented here."
    )


# Owned here: free LRRC23 and the headless RS3 precursor. Assembled RS3
# keeps its owner (l01_armc2), which ships it to the cilium.
lrrc23 = cell.stock(cytosol, "free_lrrc23", U)
headless = cell.stock(cytosol, "headless_radial_spoke_3", U)
parts: tuple[Component, ...] = (
    Rs3HeadCompletion(one=headless, pair=lrrc23, complete=third).named("l06_lrrc23_rs3_head_completion"),
    Access(pool=lrrc23).named("l06_lrrc23_free_access"),
    synthesis(headless, 0 * U / T, source="Optional flagellar RS3 precursor supply."),
    synthesis(lrrc23, 0 * U / T, source="Optional LRRC23 supply. No Translation makes it yet."),
    degradation(lrrc23, 0.05 / T, source="Borrow free ARMC2 20 T lifetime. Built-in LRRC23 is protected."),
)
start: dict[Stock, Quantity] = {lrrc23: 0 * U, headless: 0 * U}
