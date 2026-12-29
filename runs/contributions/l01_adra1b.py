"""Alpha1B partitions the existing noradrenaline and Gq pools.

P35368 Gq coupling. PMID 10598792 identifies alpha1B-linked inositol
phosphate formation and calcium mobilization in human U373 MG cells.
Their receptor binding capacity 32 ± 3 fmol/mg protein cannot define
an initial U amount without protein mass and unit calibration.

Vary surface alpha1B at fixed ligand and alpha1A input in a conditional
coexpression scenario. Compare alpha1A recruitment, NET uptake and PLC
response. Count both complexes in ligand and receptor totals, ternary
additionally holds one Gq and GDP until exchange or release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_adra1a import AdrenergicCapture
from runs.contributions.l08_net import external
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaOneB(AdrenergicCapture):
    source = (
        "Borrow alpha1A ordered encounters and exchange at 1/(U T), "
        "1 T residence. Hold rates equal to isolate subtype abundance. "
        "Assume surface cohort stable over short ligand pulse."
    )


surface, bound, coupled = (cell.stock(cytosol, name, U) for name in
                           ("surface_adra1b", "na_adra1b", "na_adra1b_gnaq_gdp"))
parts: tuple[Component, ...] = (
    AlphaOneB(ligand=external, receptor=surface, bound=bound, ternary=coupled,
              inactive=resting, engaged=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U, coupled: 0 * U}
