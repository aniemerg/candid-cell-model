"""A surface SYNJ1 pulse redistributes soluble and membrane inositides.

Compare ORP6-accessible PI4P and BPNT1 delivery at fixed PLC input.
Hydrolysis competes against PLC for the surface lipid, then against
ITPKA/B for the soluble messenger. One phosphate per hydrolysis and
one retained inositol backbone in each product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2, ip3
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_bpnt1 import ip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SynaptojaninPartition(Component):
    source = (
        "O43426 RHEA:19797. PMID 33349335 isolated 5-phosphatase domain "
        "accepts IP3 and diC8-PI(4,5)P2. Use IP3 Km 96 micromolar at "
        "l10_inpp5a scale 10 micromolar/U. Assume 1 U midpoint on the "
        "surface lipid, avoiding transfer of 18 micromolar for a different "
        "diC8 trisphosphate. Assume common 1/T turnover and competition "
        "at a membrane-recruited site, buffered Mg and water. Omit Sac1 "
        "activity during the initial pulse."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + lipid + soluble / 9.6)
    membrane = cycle(rate=_rate * lipid,
                     per_cycle=[move(1, lipid, mono), form(1, pi)], publish_extent=True)
    clear = cycle(rate=_rate * soluble / 9.6,
                  per_cycle=[move(1, soluble, bis), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_active_synj1", U)
reaction = SynaptojaninPartition(enzyme=active, lipid=pip2, mono=pm_pi4p,
                                 soluble=ip3, bis=ip2, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Supply a membrane-recruited cohort conditionally."),
    degradation(active, 0.05 / T, source="Borrow INPP5A mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
