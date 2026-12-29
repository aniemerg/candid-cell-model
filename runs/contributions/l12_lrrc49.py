"""Q8IUZ0-4, PMID 34782749 and doi:10.1038/s41467-026-73195-w.
CSTPP1 and CSTPP2/LRRC49 show reciprocal stability dependence in
human cells. Model protection in the pair. Substitute two individual
chains for each l12_tpgs2 scaffold unit, varying their arrival delay.
Read unpaired loss and downstream TTLL1 branch initiation. Each
scaffold, TPGS2-bound set and resulting holoenzyme retains one
chain of each type. Existing complex retirement removes both.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tpgs2 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldPairing(BAF45Binding):
    source = (
        "Assume effective 1:1 association at 1/(U T) and 0.5/T "
        "release as in the TPGS2 step. Only unpaired chains turn "
        "over before holoenzyme completion. No measured lifetimes."
    )


one = cell.stock(cytosol, "free_cstpp1", U)
two = cell.stock(cytosol, "free_lrrc49_iso4", U)
parts: tuple[Component, ...] = (
    ScaffoldPairing(scaffold=one, partner=two, assembled=scaffold),
    Access(pool=one).named("cstpp1_access"),
    Access(pool=two).named("lrrc49_access"),
    Access(pool=scaffold).named("cstpp_pair_access"),
    synthesis(one, 0 * U / T, source="Optional CSTPP1 input."),
    synthesis(two, 0 * U / T, source="Optional LRRC49 isoform 4 input."),
    degradation(one, 0.25 / T, source="Assume free lifetime two binding residences."),
    degradation(two, 0.25 / T, source="Assume symmetric free loss to isolate partner limitation."),
)
start: dict[Stock, Quantity] = {one: 0 * U, two: 0 * U}
