"""MAR03988 chemistry for a finite free GlcNAc-beta1,4-GlcNAc
cohort. Compare NAGK ATP consumption and AMDHD2 acetate delivery
against the same amount of free monomer. Two residues per dimer
join the existing luminal export route. The mannosylated CTBS
substrate is a separate cohort and never supplies a free dimer here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_ctbs import active
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import lumen
from runs.nuclear_inventory import cell


class SolubleChitobiase(Component):
    source = (
        "Use lysosomal CTBS Q01459 for a reducing-end cut (PMID 2531691), "
        "leaving GEM HEX isoenzyme shares unresolved. Rat liver PMID 2751306 "
        "free di-N-acetylchitobiose Km 6.3 mM, borrowed at local 1 mM/U. "
        "Assume 1/T saturated turnover per mature enzyme, permissive pH, "
        "buffered water and negligible competing mannosylated substrate."
    )
    enzyme: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=turnover * enzyme * dimer / (6.3 * U + dimer),
                per_cycle=[spend(1, dimer), form(2, monomer)], publish_extent=True)


pair = cell.stock(lysosome, "di_n_acetylchitobiose", U)
route = SolubleChitobiase(enzyme=active, dimer=pair, monomer=lumen)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {pair: 0 * U}
