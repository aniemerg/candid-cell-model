"""Compare RHCG substrate delivery at matched epithelial RHBG input.
Surface plus displaced carrier changes only by l08_rhbg supply and loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_ank3 import ank3
from runs.contributions.l08_rhbg import sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RhbgRetention(Component):
    source = (
        "PMID 15611082, polarized kidney epithelia: ankyrin G supports "
        "basolateral anchorage of human RhBG. Assume intact sorting signal. "
        "In the dilute carrier limit, rapid scaffold equilibration leaves "
        "K/(K+free ANK3) susceptible to displacement without appreciable "
        "ANK3 depletion. Assume K=1 U, unprotected residence 1 T and "
        "return in 2 T within the existing 10 T surface loss timescale. "
        "Displaced sites are temporarily inaccessible to the basolateral bath."
    )
    scaffold: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    escape = parameter(1 / T, nonnegative=True)
    sorting = parameter(0.5 / T, nonnegative=True)
    drift = flow(source=surface, target=displaced,
                 rate=escape * surface * half / (half + scaffold), publish_total=True)
    restore = flow(source=displaced, target=surface, rate=sorting * displaced)


displaced = cell.stock(cytosol, "displaced_rhbg_sites", U)
parts: tuple[Component, ...] = (
    RhbgRetention(scaffold=ank3, surface=sites, displaced=displaced),
    Access(pool=sites).named("rhbg_surface_access"),
)
start: dict[Stock, Quantity] = {displaced: 0 * U}
