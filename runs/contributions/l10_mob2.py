"""Q70IA6. At fixed uncommitted NDR2 compare LATS1 association
and PP6 access to phospho-MOB1 with increasing available MOB2.
Each NDR2 binds one partner. Preserve MOB1 phosphorylation in
the complex. End before activation, leaving the separate competent
pool in l12_stk38l unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_ankrd28 import marked
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NdrAdaptor(EffectorBinding):
    source = (
        "PMC2937529 human MOB2 associates with inactive NDR kinases "
        "and competes with MOB1. Model partner selection only given "
        "the different activation finding in PMID 15067004. Assume "
        "pT35 MOB1 eligible and equal encounter 1/(U T) and 2 T "
        "dwell, not a measured affinity comparison."
    )


ndr, mob2, paired1, paired2 = states = tuple(cell.stock(cytosol, name, U) for name in (
    "uncommitted_ndr2", "free_mob2", "ndr2_mob1_pt35", "ndr2_mob2",
))
parts: tuple[Component, ...] = (
    NdrAdaptor(site=ndr, free=marked, bound=paired1).named("ndr2_mob1_binding"),
    NdrAdaptor(site=ndr, free=mob2, bound=paired2).named("ndr2_mob2_binding"),
    *(part for s, label in ((ndr, "uncommitted_ndr2"), (mob2, "mob2")) for part in (
        Access(pool=s).named(label + "_access"),
        synthesis(s, 0 * U / T, source="Conditional soluble precursor cohort."),
        degradation(s, 0.1 / T, source="Borrow NDR2 active lifetime 10 T, protect bound forms."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
