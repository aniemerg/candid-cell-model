"""O94813 PMID 10102268 supports physical laminin-1 binding.
Select full-length extracellular SLIT2. Bound ligand is temporarily
outside the free ROBO1-accessible pool. Assume spatial separation of
complexes from ROBO1 and nidogen during residence as a limiting case,
without asserting overlapping epitopes or altered receptor activity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_robo1 import ligand
from runs.contributions.l09_mmp19 import SolubleG3Contact, laminin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlitRetention(SolubleG3Contact):
    source = (
        "Borrow soluble laminin capture 1/(U T) and 2 T residence. "
        "Assume one accessible interaction per laminin-111 trimer."
    )


held = cell.stock(cytosol, "extracellular_slit2_laminin111", U)
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("free_slit2_access"),
    SlitRetention(fragment=ligand, ligand=laminin, complexed=held),
)
# Compare SRGAP1 recruitment at fixed SLIT2 and varying laminin.
# Include held in ligand and laminin totals. No CDC42 action by held.
start: dict[Stock, Quantity] = {held: 0 * U}
