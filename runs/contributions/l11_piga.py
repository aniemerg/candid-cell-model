"""Supply the PIGA-containing core to existing PIGY recruitment.

At fixed PIGY, ER PI and UDP-GlcNAc compare GlcNAc-PI production
and subsequent PIGL release of acetate. Count one PIGA in each
pre-existing or newly formed core and each PIGY-loaded complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_pigy import core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreAssembly(Component):
    source = (
        "P37287 RHEA:14789. PMID 8900170 human ER PIGA-PIGH association, "
        "PMID 16162815 six subunits recovered without PIGY. Assume one "
        "PIGA per PIGH equivalent and rapid incorporation of four other "
        "buffered partners. Borrow PIGY binding rate and 2/T availability. "
        "Stable core for this pulse, with activity and PI transfer solely "
        "through l06_pigy after PIGY loading."
    )
    catalytic: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    available = share(catalytic, capacity=limit * catalytic, grant=proportional)
    scaffold = share(partner, capacity=limit * partner, grant=proportional)
    assemble = cycle(rate=binding * catalytic * partner,
                     per_cycle=[move(1, catalytic, assembled), spend(1, partner)], publish_extent=True)


piga = cell.stock(cytosol, "er_free_piga", U)
pigh = cell.stock(cytosol, "er_free_pigh", U)
parts: tuple[Component, ...] = (
    CoreAssembly(catalytic=piga, partner=pigh, assembled=core).named("piga_coreassembly"),
    *(part for subunit in (piga, pigh) for part in (
        synthesis(subunit, 0 * U / T, source="Optional free subunit pulse beyond initial cores."),
        degradation(subunit, 0.1 / T, source="Borrow PIGL 10 T lifetime for unassembled protein."),
    )),
)
start: dict[Stock, Quantity] = {piga: 0 * U, pigh: 0 * U}
