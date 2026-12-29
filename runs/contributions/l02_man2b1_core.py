"""RHEA:84979, PMID 16115860 human lysosomal core catabolism.
Remove alpha1,3 mannose while retaining both core GlcNAc residues.
This supplies the existing CTBS substrate. Allow early CTBS as for
l02_ctbs_arms, which gives the RHEA:84975 substrate instead.
Both paths retain the alpha1,6 arm until MAN2B2 can act.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_man2b1 import active, branched, mannose, lysosome
from runs.contributions.l03_ctbs import Chitobiase, active as ctbs, intact, lumen
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class Alpha13Removal(AggrecanCollagenase):
    source = (
        "Match MAN2B1 dilute 1/(U T) capture and assume a 1 T "
        "hydrolysis delay. Acidic lumen and water buffered."
    )


core = cell.stock(lysosome, "free_branched_man3glcnac2", U)
held = cell.stock(lysosome, "man2b1_branched_man3glcnac2", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("man2b1_available_sites"),
    Access(pool=core).named("man3glcnac2_order"),
    Alpha13Removal(enzyme=active, substrate=core, bound=held, residual=intact,
                   released=mannose, finish=1 / T),
    Chitobiase(enzyme=ctbs, intact=core, trimmed=branched, sugar=lumen).named("ctbs_man3"),
)
# Compare MAN2B2 delivery with equal CTBS but varied MAN2B1. Each
# initial or occupied core contains three mannose and two GlcNAc.
start: dict[Stock, Quantity] = {core: 0 * U, held: 0 * U}
