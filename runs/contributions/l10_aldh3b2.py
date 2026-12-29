"""R-HSA-6808464. Optional NAD-dependent ALDH3B2 on lipid droplets.

PMID 25286108 supports mouse droplet localization and activity.
PMID 31847104 reports human placental protein detection, which does
not establish human activity. Keep both competent enzyme and a local
hexadecanal pulse conditional. No transport from ER or plasma membrane
aldehyde pools is inferred. Follow palmitate into the existing fatty
acid pool and retain one cytosolic NADH per C16 aldehyde oxidized.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_aldh3b1 import FattyAldehydeOxidation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DropletOxidation(FattyAldehydeOxidation):
    source = (
        "R-HSA-6808464. Borrow ALDH3B1 dilute 1/T at unit enzyme "
        "and NAD+. Assume lipidated active enzyme, accessible droplet "
        "substrate, buffered water and protons."
    )


active = cell.stock(cytosol, "droplet_active_aldh3b2", U)
substrate = cell.stock(cytosol, "droplet_hexadecanal", U)
parts: tuple[Component, ...] = (
    DropletOxidation(enzyme=active, aldehyde=substrate, acid=palmitate, oxidized=nad, reduced=nadh),
    synthesis(active, 0 * U / T, source="Only a supplied active cohort."),
    degradation(active, 0.1 / T, source="Borrow ALDH3B1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, substrate: 0 * U}
