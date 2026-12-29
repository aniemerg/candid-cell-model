"""Reactome R-HSA-432956. BP230 recruitment after BP180 assembly.
Structure S0969212619300942 supports beta4 recognition in human
keratinocytes. PMID 26330528 supports the plaque architecture.
Follow the epidermal DST isoform only. Resolve one additional keratin
contact independently of the plectin-associated filament.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col17a1 import surface
from runs.contributions.l02_hemidesmosome import anchored
from runs.contributions.l02_igsf5 import JunctionalMagi
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlaqueAddition(JunctionalMagi):
    source = (
        "One intact collagen XVII trimer, one BP230 and one secondary "
        "keratin contact per anchored beta4. Use reversible 1:1 steps "
        "at 1/(U T) and 0.5/T, with reverse-order departure. During this "
        "short assembly interval assign ADAM10 access only to unengaged "
        "trimers as a hypothesis. No change to enzyme activity inferred."
    )


bp230, plaque, recruited, connected = (
    cell.stock(cytosol, name, U) for name in (
        "epidermal_bp230", "beta4_plectin_bp180", "beta4_plectin_bp180_bp230",
        "bp230_secondary_keratin_anchor",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=anchored).named("beta4_anchor_access"),
    Access(pool=surface).named("surface_col17a1_access"),
    Access(pool=plaque).named("bp180_plaque_access"),
    Access(pool=recruited).named("bp230_plaque_access"),
    PlaqueAddition(ligand=anchored, free=surface, occupied=plaque).named("dock_bp180"),
    PlaqueAddition(ligand=plaque, free=bp230, occupied=recruited).named("dock_bp230"),
    PlaqueAddition(ligand=recruited, free=accessible, occupied=connected).named("bp230_keratin"),
)
# At equal anchors compare DSC2 access and collagen shedding with BP230.
# Each plaque stage retains one laminin, receptor, IF-plectin and trimer.
start: dict[Stock, Quantity] = {s: 0 * U for s in (bp230, plaque, recruited, connected)}
