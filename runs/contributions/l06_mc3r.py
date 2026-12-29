"""Compare MC3R with MC4R at equal receptor input and track
Gs exchange and cAMP. Count one peptide in each occupied receptor
across all three melanocortin routes. A mixed pulse is optional.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_mc4r import vip, msh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MC3Exchange(vip.PeptideExchange):
    source = (
        "P41968 PMID 8463333 and 19329486. Isolate alpha-MSH and Gs "
        "coupling, with permissive extracellular calcium. Borrow MC4R "
        "1 T encounter at unit peptide, 1 T residence and unit exchange "
        "scale. Omit constitutive activity and internalization."
    )


surface = cell.stock(cytosol, "surface_mc3r", U)
bound = cell.stock(cytosol, "mc3r_msh", U)
parts: tuple[Component, ...] = (
    MC3Exchange(ligand=msh, receptor=surface, bound=bound, assembled=vip.trimer,
                alpha=vip.active, beta_gamma=vip.partner, donor=vip.gtp, released=vip.gdp),
    Access(pool=surface).named("mc3r_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional surface delivery."),
    degradation(surface, 0.1 / T, source="Borrow unbound CRHR1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U}
