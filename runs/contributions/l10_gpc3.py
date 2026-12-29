"""Finite GPC3 occupancy can partition the extracellular WNT3A pulse.

P51654 GO:0060828. PMCID PMC6783318, recombinant human Wnt3a and
purified Fc-tagged GPC3 pull-down, motivates reversible association.
Assume the surface-bound fraction is temporarily outside the soluble
NOTUM substrate pool. This accessibility assumption is replaceable.
No inference about signaling, uptake or shielding of the ester itself.
Keep the l03_porcn extracellular stock indexing convention.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_porcn import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandRetention(Component):
    source = (
        "Assume a closed cohort of mature surface binding sites. Capture "
        "competes with NOTUM on the same one T scale at unit capacity. "
        "Assume one T residence and proportional access up to 3 pools/T."
    )
    sites: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    bind = cycle(
        rate=binding * sites * ligand,
        per_cycle=[spend(1, sites), spend(1, ligand), form(1, occupied)],
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, sites), form(1, ligand)],
    )


free = cell.stock(cytosol, "surface_gpc3", U)
bound = cell.stock(cytosol, "surface_gpc3_wnt3a", U)
retention = LigandRetention(sites=free, ligand=outside, occupied=bound)
parts: tuple[Component, ...] = (retention,)
# Add bound to outside and stripped for secreted ligand, and to acylated stocks for C16:1.
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}
