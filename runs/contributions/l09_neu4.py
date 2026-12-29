"""Human-GEM 2.2 MAR12061 is already supplied by l11_b4galnt1
and catalyzed by HexA with GM2A in l02_gm2a. Continue its GM3
product to the same lactosylceramide pool as GLA and release one
Neu5Ac for SLC17A5. No direct transfer back to Golgi GM3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_gm2a import gm3
from runs.contributions.l05_slc17a5 import lumen
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_gla import laccer
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GM3Hydrolysis(Component):
    source = (
        "PMID 15213228, human lysosomal NEU4 with ganglioside activity. "
        "UniProt human NEU4 EC 3.2.1.18 GM3 reaction. Restrict enzyme "
        "to lumen-accessible fraction and assume permissive acidity, "
        "water and lipid presentation. Borrow unit-input 1 T cleavage "
        "from HexA with access included in the coefficient."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * lipid,
                   per_cycle=[move(1, lipid, product), form(1, sugar)], publish_extent=True)


active = cell.stock(lysosome, "active_neu4", U)
parts: tuple[Component, ...] = (
    GM3Hydrolysis(enzyme=active, lipid=gm3, product=laccer, sugar=lumen),
    synthesis(active, 0.1 * U / T, source="Assume unit lysosomal cohort as for HexA."),
    degradation(active, 0.1 / T, source="Assume 10 T mean active residence."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
