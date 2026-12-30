"""Q9Y3I1. PMID 18495667 FP interaction and PMID 42282567
cryo-EM and activity assays support SKP1-FBXO7-PI31 assembly
and FBXO7 engagement of the 20S interior with beta5 inhibition.
Test whether occupied cores are transiently unavailable for cap
assembly. No claim of inhibition of all catalytic sites. Count
one PI31 here versus two on the alternate l09_pi31 route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_pi31 import inhibitor, core
from runs.contributions.l09_skp1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MixedOccupancy(InhibitorBinding):
    source = (
        "Assume rapid exchange of free SKP1 across the envelope. "
        "Resolve one of each partner per occupied core, in one "
        "possible assembly order. Borrow SKP1 docking 1/(U T) and "
        "PI31 residence 2 T. No additional CUL1 or donor required."
    )


factor, pair, mixed, held = (
    cell.stock(cytosol, name, U) for name in (
        "available_fbxo7", "skp1_fbxo7", "skp1_fbxo7_pi31", "skp1_fbxo7_pi31_20s",
    )
)
parts: tuple[Component, ...] = (
    MixedOccupancy(inhibitor=factor, partner=adaptor, bound=pair).named("fbxo7_skp1"),
    MixedOccupancy(inhibitor=pair, partner=inhibitor, bound=mixed).named("fbxo7_pi31"),
    MixedOccupancy(inhibitor=mixed, partner=core, bound=held).named("fbxo7_core"),
    *(Access(pool=s).named("fbxo7_" + key + "_access")
      for s, key in ((factor, "free"), (pair, "pair"), (mixed, "mixed"))),
    synthesis(factor, 0 * U / T, source="Optional cytosolic FBXO7 pulse."),
    degradation(factor, 0.1 / T, source="Borrow free PI31 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, pair, mixed, held)}


# FBXO7 (UniProt Q9Y3I1, GO:0043130) supplies the cytosol pool read by MixedOccupancy.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "FBXO7", factor, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
