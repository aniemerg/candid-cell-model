"""At fixed aminoacylation output, increasing active PPA1 accelerates
phosphate return to GAPDH and MTAP. Hydrolysis alone preserves
2 PPi + Pi in phosphorus equivalents. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyrophosphateHydrolysis(Component):
    source = (
        "Q15181 RHEA:24576 PMID 33036755. Borrow Mg.PPi Km 140 micromolar "
        "from purified human erythrocyte activity (PMID 656444), without "
        "assuming isoform identification. Approximate PPi as Mg-complexed "
        "at fixed free Mg, local 100 micromolar/U as in l10_mvk. Assume "
        "a limiting 1/T per active site on the aminoacylation timescale."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    maximal = parameter(1 / T, nonnegative=True)
    km = parameter(1.4 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=maximal * sites * substrate / (km + substrate),
        per_cycle=[spend(1, substrate), form(2, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_ppa1_sites", U)
reaction = PyrophosphateHydrolysis(sites=active, substrate=ppi, product=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced site replacement at 1 U."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime, slower than PPi processing."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
