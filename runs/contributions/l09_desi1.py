"""Q6ICB0 RHEA:19233. PMID 35427157 reports fluorescent substrate
thioesterase activity of PPPDE family enzymes. Use a defined accessible
protein-site pulse with one thioesterified C16 chain. No physiological
protein specificity, SUMO cleavage or lysosomal access inferred. Keep
the CLN5 and PPT1 lysosomal cohorts separate. Free palmitate enters
the cytosolic FATP2 and FABP1 competition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicDepalmitoylation(Component):
    source = (
        "Assume dilute accessible sites and a 1/T loss hazard at unit "
        "active enzyme as in l09_ppt1. Do not transfer reporter kinetics. "
        "One water per hydrolysis, water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * acylated,
                      per_cycle=[move(1, acylated, thiol), form(1, acid)], publish_extent=True)


active = cell.stock(cytosol, "active_desi1", U)
substrate = cell.stock(cytosol, "desi1_accessible_s_palmitoyl_sites", U)
product = cell.stock(cytosol, "desi1_released_thiols", U)
route = CytosolicDepalmitoylation(enzyme=active, acylated=substrate, thiol=product, acid=palmitate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume unit active steady state."),
    degradation(active, 0.1 / T, source="Borrow PPT1 illustrative lifetime."),
)
# Acylated plus released sites is conserved. Product counts gross C16
# release even after fatty acid binding or conversion to acyl-CoA.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, product: 0 * U}
