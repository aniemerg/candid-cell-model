"""Q70IA6. At fixed uncommitted NDR2 compare LATS1 association
and PP6 access to phospho-MOB1 with increasing available MOB2.
Each NDR2 binds one partner. Preserve MOB1 phosphorylation in
the complex. End before activation, leaving the separate competent
pool in l12_stk38l unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import delivery_sources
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


# Human MOB2 (UniProtKB Q70IA6, GO:0005829 cytosol, IDA) supplies NdrAdaptor.
# Human MOB2 binds STK38 and STK38L. Consider the cytosolic adaptor available before
# association with an NDR kinase. Binding alone does not establish activation. UniProtKB
# Q70IA6, GO:0005829.
# Supply the unbound adaptor before competition for NDR2. Assume one cytosolic maturation
# delay before use.
# Human Protein Atlas hepatocytes, ENSG00000182208, 10.3 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 237/400 T from the UniProt chain length. Select MOB2 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "MOB2", mob2, location="cytosol", route="fold",
    resident=True, residues=237, ncpm=10.3, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
