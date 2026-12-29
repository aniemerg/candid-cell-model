"""R-HSA-399928. PMID 16286926, SEMA3A-induced FARP2 release and
Rnd1 recruitment. Use the same NRP1:PLXNA1 choice as FARP2.
Compare RhoA reset by p190A and RAC1 occupancy of plexin across
SEMA3A input. Bound retains one receptor unit, its FES and phosphate
and one GTP-RND1 with negligible hydrolysis during the pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fes_plexin import marked
from runs.contributions.l01_rnd1 import rnd
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RndPlexinContact(SkaPairing):
    source = ("Restrict to marked receptors after FARP2 departure or "
              "direct ligand capture. Assume a single Rho-family site "
              "shared with RAC1, equal 1/(U T) capture and 2 T dwell. "
              "Do not assign an RRAS catalytic step to occupied receptor.")


bound = cell.stock(cytosol, "fes_liganded_phospho_plxna1_rnd1_gtp", U)
parts: tuple[Component, ...] = (
    RndPlexinContact(first=marked, second=rnd, pair=bound),
    Access(pool=rnd).named("membrane_rnd1_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
