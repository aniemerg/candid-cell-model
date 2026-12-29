"""R-HSA-8853686, PMID 11350179. Select free lysosomal Man5GlcNAc
with two peripheral mannoses accessible before the branched Man3
core. No direct routing of Golgi-linked or cytosolic glycans. Assume
distributive removal and pool intermediate Man4 isomers retaining
that core. Count five or four mannoses in each corresponding bound
or free species. Each released mannose is available for export.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_man2b1_core import Alpha13Removal, active, branched, mannose, lysosome
from runs.nuclear_inventory import cell


class OuterMannose(Alpha13Removal):
    source = (
        "Borrow MAN2B1 core capture 1/(U T) and 1 T hydrolysis delay "
        "for both outer cuts. Each bound pool reserves one MAN2B1. "
        "Acid and water buffered. Specific arm order unresolved."
    )


five, four, held5, held4 = (cell.stock(lysosome, key, U) for key in (
    "free_man5glcnac", "free_man4glcnac", "man2b1_man5glcnac", "man2b1_man4glcnac"))
parts: tuple[Component, ...] = (
    OuterMannose(enzyme=active, substrate=five, bound=held5, residual=four,
                 released=mannose, finish=1 / T).named("trim_man5glcnac"),
    OuterMannose(enzyme=active, substrate=four, bound=held4, residual=branched,
                 released=mannose, finish=1 / T).named("trim_man4glcnac"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (five, four, held5, held4)}
