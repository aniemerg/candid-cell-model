"""O60882. PMC3834655 ameloblast-lineage and cadherin ectodomain
assays support MMP20 cleavage. Restrict to an optional developing
ameloblast cohort with accessible E-cadherin. Compare p120 capture
and PS1-dependent beta-catenin release. Count each released ectodomain
equivalent against its membrane or processed tail.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_adam15 import AlternativeCadherinShedding, pair, shed, stub
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Enamelysin(AlternativeCadherinShedding):
    source = (
        "Assume one effective shedding event on unanchored CDH1 "
        "with a PS1-accessible residual tail. Exact fragment identity "
        "unresolved. Borrow ADAM15 1/(U T) activity with buffered water "
        "and permissive extracellular metal occupancy."
    )


active = cell.stock(cytosol, "extracellular_active_mmp20", U)
parts: tuple[Component, ...] = (
    Enamelysin(enzyme=active, substrate=pair, ectodomain=shed, retained=stub),
    synthesis(active, 0 * U / T, source="Optional mature secreted ameloblast pulse."),
    degradation(active, 0.05 / T, source="Borrow MMP3 extracellular 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
