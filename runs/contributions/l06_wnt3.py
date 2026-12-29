"""OPR-P56703-O75581. Distinguish human WNT3 from WNT3A.
At fixed WNT8A and FZD8 vary accessible mature WNT3. Compare both
priming extents and CK1 recruitment. Each priming commits one ligand,
FZD8 and LRP6 and transfers one phosphate. Retain all three through
the shared primed state using extents for identity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_wnt8a import WntEightSignal, fzd8, receptor, client, primed, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntThreeSignal(WntEightSignal):
    source = (
        "doi:10.1038/s41594-019-0216-z human WNT3 with mouse FZD8 "
        "domain. Assume conserved binding and count one Wnt per FZD8 "
        "even in paired units. Apply the LRP6 co-receptor model of "
        "PMID 36893265 and WNT8A encounter rates as a hypothesis, "
        "without assigning a dimer requirement or affinity difference."
    )


outside = cell.stock(cytosol, "external_wnt3", U)
bound = cell.stock(cytosol, "surface_wnt3_fzd8_lrp6", U)
route = WntThreeSignal(ligand=outside, frizzled=fzd8, receptor=receptor, engaged=bound,
                       kinase=client, product=primed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route, Access(pool=fzd8).named("surface_fzd8_access"))
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}
