"""O75038, RHEA:33179. Optional neuronal membrane PLC-eta2 signal.

PMID 18361507 reports PIP2 Km 14.4 µM and Vmax 12.6 µmol/min/mg
for purified human PH-through-C2 construct in lipid vesicles. Neither
aqueous concentration nor mass-normalized Vmax supplies a surface
turnover constant. Follow the beta-gamma-dependent increment assuming
the accessible Go partner is compatible with beta1-gamma2. Keep water,
calcium and protons buffered. Surface DAG enters DGKA, while competing
SYNJ2 would release phosphate and preserve membrane PI4P instead.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_bdkrb2 import dag, ip3, pip2
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EtaHydrolysis(Component):
    source = (
        "Assume fast nondepleting beta-gamma engagement, half response "
        "at 1 U partner. Use the initial 1 U PIP2 pool as a provisional "
        "half saturation and 1/T turnover as for surface PLC-beta."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=turnover * enzyme * signal / (signal + 1 * U) * substrate / (substrate + 1 * U),
        per_cycle=[spend(1, substrate), form(1, lipid), form(1, soluble)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_plch2", U)
reaction = EtaHydrolysis(enzyme=active, signal=partner, substrate=pip2, lipid=dag, soluble=ip3)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
