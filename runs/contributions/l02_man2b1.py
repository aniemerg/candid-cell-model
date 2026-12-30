"""O00754, RHEA:84975, PMID 16115860. Select lysosomal MAN2B1.

A branched Man3GlcNAc pulse already lacks the second core GlcNAc.
Cleaving alpha1,3 exposes the alpha1,6 substrate handled by MAN2B2.
This entry is distinct from CTBS removal of reducing-end GlcNAc.
Add three times remaining branched input to the l09_mannose balance.
Completed digestion supplies GlcNAc for export and NAGK salvage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_mannose import MannoseRelease, core, mannose
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(lysosome, "active_man2b1", U)
branched = cell.stock(lysosome, "branched_man3glcnac", U)
parts: tuple[Component, ...] = (
    # Borrow the MAN2B2 dilute transfer scale and buffered acidic lumen.
    MannoseRelease(enzyme=active, substrate=branched, residual=core,
                   mannose=mannose).named("man2b1"),
    synthesis(active, 0.1 * U / T, source="Assume balanced lysosomal delivery at 1 U."),
    degradation(active, 0.1 / T, source="Borrow MAN2B2 mean 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, branched: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_man2b1 = measured_lifetime("MAN2B1", active)
parts = life_man2b1.renew(parts)
start.update(life_man2b1.start)
