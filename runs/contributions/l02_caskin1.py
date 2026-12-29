"""Q8WXD9 and PMC3158819. CASKIN1 and Mint1 use overlapping
binding determinants on the CASK CaMK domain. Restrict exchange to
free core, excluding LIN7 or neurexin-bound states. At matched
CASK and Mint1 compare NR2B vesicle delivery after CASKIN1 recruitment.
Count one CASK per alternative complex and every downstream Mint1
scaffold. Assume cytosolic subunits stable during a neuronal pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l08_lin7b import core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaskCompetition(MatrixContact):
    source = (
        "Borrow LIN7 assembly 1/(U T) and release 0.5/T for both "
        "partners. Do not transfer isolated peptide affinities to "
        "full scaffold assemblies."
    )


cask, mint, caskin, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_cask", "free_apba1", "free_caskin1", "cask_caskin1",
))
parts: tuple[Component, ...] = (
    CaskCompetition(receptor=cask, matrix=mint, bound=core).named("cask_mint1_assembly"),
    CaskCompetition(receptor=cask, matrix=caskin, bound=occupied).named("cask_caskin1_assembly"),
    Access(pool=cask).named("cask_camk_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
