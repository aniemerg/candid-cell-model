"""CPX-1762 inferred homotrimer, Q96P44. PMID 11566190 reports
human COL21A1 expression in heart and an interrupted triple helix
with FACIT architecture. Conditional extracellular deposition only.
No specific fibril ligand follows from the domain assignments.

At matched type I precursor vary assembly-ready type XXI chains.
Compare coat occupancy and type I arrival for processing. Count
three chains per trimer through secretion and one coat per loaded
trimer. Use the measured tissue distribution only for context.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col7_export import TypeVIISecretion
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeXXITrimer(ProcollagenHomotrimer):
    source = "Borrow the FACIT type XIX assembly rate of 1 U/T at 3 U assembly-ready chains."


class TypeXXISecretion(TypeVIISecretion):
    source = "Assume soluble secretion over 2 T as for type XIX, subsequent matrix retention unresolved."


chain, folded, loaded, outbound, golgi, outside = states = tuple(
    cell.stock(cytosol, "col21a1_" + name, U) for name in (
        "er_chain", "er_trimer", "loaded", "outbound", "golgi", "extracellular",
    )
)
parts: tuple[Component, ...] = (
    TypeXXITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("col21a1_export"),
    TypeXXISecretion(cargo=golgi, secreted=outside),
    Access(pool=chain).named("col21a1_assembly_access"),
    synthesis(chain, 0 * U/T, source="Optional ER input in a connective tissue pulse."),
    degradation(chain, 0.1/T, source="Borrow free COL5A3 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
