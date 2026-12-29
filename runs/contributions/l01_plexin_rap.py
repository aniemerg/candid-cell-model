"""R-HSA-399935 suggests direct RRAS turnover. Prefer PMID 22253263
purified plexin specificity and dimer activation data, retaining RRAS
for its existing route. Choose the shared PLXNA1 cohort and membrane
RAP1B for the integrin context. Compare talin recruitment and CRMP2
priming as ligand varies. Count two receptor units per GAP dimer,
one GDP retained and one Pi released per RAP1B hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sema3a import site
from runs.contributions.l05_rap1b import active, idle
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlexinRapGap(Component):
    source = (
        "Assume ligand-bound sites pair reversibly, leaving only single "
        "sites available for CRMP2 signaling. Ignore RND potentiation. "
        "Borrow 1 T unit encounters and 2 T residence, 1/T hydrolysis "
        "at 1 U dimers. Hold surface delivery and loss negligible over pulse."
    )
    site: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pair = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=pair * site * site, per_cycle=[spend(2, site), form(1, enzyme)])
    leave = cycle(rate=off * enzyme, per_cycle=[spend(1, enzyme), form(2, site)])
    reset = cycle(rate=activity * enzyme * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


dimer = cell.stock(cytosol, "liganded_nrp1_plxna1_dimer", U)
parts: tuple[Component, ...] = (
    PlexinRapGap(site=site, enzyme=dimer, loaded=active, spent=idle, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {dimer: 0 * U}
