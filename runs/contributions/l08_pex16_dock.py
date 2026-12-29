"""Recruit soluble PEX19:PEX3 onto finite peroxisomal PEX16.

Reactome R-HSA-9603797 and PMID 19114594 describe direct targeting,
inferred in part from rat Pex3. Exclude the alternative ER route from
this pulse. At equal loaded input vary initial PEX16 and follow PEX3
insertion and PEX19 return through l08_pex3_release. Conserve free
plus occupied PEX16. Count loaded with both PEX3 and PEX19 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_pex3_release import docked, pex16
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pex16Recruitment(Component):
    source = (
        "Assume one soluble carrier-client pair per receptor, with "
        "capture on the l02_pex19 association scale. Neglect abortive "
        "release and turnover of the preassembled pulse."
    )
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=association * pair * receptor,
        per_cycle=[spend(1, pair), spend(1, receptor), form(1, complexed)],
        publish_extent=True,
    )


loaded = cell.stock(cytosol, "soluble_pex19_pex3", U)
recruitment = Pex16Recruitment(pair=loaded, receptor=pex16, complexed=docked)
parts: tuple[Component, ...] = (recruitment,)
start: dict[Stock, Quantity] = {loaded: 0 * U}
