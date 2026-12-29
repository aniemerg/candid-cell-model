"""MAR06257. PMID 12351693 recombinant human OATP-F uptake,
apparent T4 and reverse T3 Km about 90 and 130 nM. Assume
100 nM/U accessible free hormone on both sides. Conditional
neural surface cohort without a second endothelial barrier.
Distinguish DIO3 reverse T3 from receptor-active T3.

Compare DIO1 substrate and SULT1B1 capture after a T4 pulse
at varying extracellular reverse T3. Every molecule transferred
preserves four or three iodine atoms respectively. Include free
iodide released by deiodination in the downstream balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_dio3 import t4, rt3
from runs.contributions.l08_thyroxine import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThyroxineCompetition(Component):
    source = (
        "Assume shared sites, symmetric rates at equal volumes and "
        "buffered counterions. Borrow MCT8 1/T saturated turnover."
    )
    active: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    ri: Stock = reads_amount(U)
    ro: Stock = reads_amount(U)
    kt = parameter(0.9 * U, within=(0.001, 1000))
    kr = parameter(1.3 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * active / (1 + (ti + to) / kt + (ri + ro) / kr)
    take_t = flow(source=to, target=ti, rate=_capacity * to / kt, publish_total=True)
    give_t = flow(source=ti, target=to, rate=_capacity * ti / kt, publish_total=True)
    take_r = flow(source=ro, target=ri, rate=_capacity * ro / kr, publish_total=True)
    give_r = flow(source=ri, target=ro, rate=_capacity * ri / kr, publish_total=True)


active = cell.stock(cytosol, "surface_oatp1c1", U)
external = cell.stock(cytosol, "reverse_triiodothyronine_outside", U)
parts: tuple[Component, ...] = (
    ThyroxineCompetition(active=active, ti=t4, to=outside, ri=rt3, ro=external),
    synthesis(active, 0 * U / T, source="Optional neural cohort, no sustained input."),
    degradation(active, 0.05 / T, source="Assume 20 T surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, external: 0 * U}
