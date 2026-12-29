"""P01270. At fixed extracellular hormone, compare cAMP and Axin
recruitment as GDP-loaded Gs varies. Each encounter holds one ligand,
one receptor, Gs alpha-GDP and beta-gamma. Exchange returns occupied
PTH1R, beta-gamma and GDP. Existing GTPase and cyclase routes act next.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_pth import occupied
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adrb2 import trimer, partner, active, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PthCoupling(Component):
    source = (
        "PMID 35932760 human PTH1R-Gs structures with endogenous "
        "ligand. Assume a GDP-bearing encounter preceding rapid "
        "nucleotide exchange. Borrow PTH docking 1/(U T) and 0.5/T "
        "escape, ADRB2 1 T exchange at unit GTP. Retain hormone after "
        "exchange. Model transient exclusion of LRP6 during Gs capture "
        "and omit endosomal persistence in this early surface window."
    )
    receptor: Stock = reads_amount(U)
    heterotrimer: Stock = reads_amount(U)
    encounter: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * receptor * heterotrimer,
                    per_cycle=[move(1, receptor, encounter), spend(1, heterotrimer)])
    escape = cycle(rate=release * encounter,
                   per_cycle=[move(1, encounter, receptor), form(1, heterotrimer)])
    exchange = cycle(rate=activation * encounter * gtp,
                     per_cycle=[move(1, encounter, receptor), move(1, gtp, gdp),
                                form(1, alpha), form(1, partners)], publish_extent=True)


bound = cell.stock(cytosol, "surface_pth_pth1r_gs_gdp", U)
parts: tuple[Component, ...] = (
    PthCoupling(receptor=occupied, heterotrimer=trimer, encounter=bound, alpha=active,
                partners=partner, gtp=gtp, gdp=gdp),
    Access(pool=occupied).named("occupied_pth1r_access"),
    Access(pool=bound).named("pth1r_gs_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
