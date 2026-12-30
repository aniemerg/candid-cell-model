"""MAR01451 cytosolic IPP supply in l10_pmvk.

At matched MVK input compare TRIT1 modification and GGPS1 elongation
as IDI1 varies. Exchange preserves one C5 group and its diphosphate.
Only cytosol-accessible enzyme is counted here.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_dolichol import ipp
from runs.contributions.l06_trit1 import donor as dmapp
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IsopentenylExchange(Component):
    source = (
        "Human recombinant isomerase PII S0003986196903124, IUPHAR 646, "
        "IPP Km 33 micromolar at pH 7 with Mg. Borrow 100 micromolar/U "
        "from MVK, assume same DMAPP scale and 1/T turnover. Assume "
        "twofold DMAPP preference at equal amounts as a replaceable bias."
    )
    enzyme: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    allylic: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    reverse_weight = parameter(0.5, nonnegative=True)
    _rate = turnover * enzyme / (0.33 * U + terminal + allylic)
    forward = flow(source=terminal, target=allylic,
                   rate=_rate * downhill.of(terminal, reverse_weight * allylic), publish_total=True)
    reverse = flow(source=allylic, target=terminal,
                   rate=_rate * downhill.of(reverse_weight * allylic, terminal), publish_total=True)


active = cell.stock(cytosol, "active_idi1", U)
route = IsopentenylExchange(enzyme=active, terminal=ipp, allylic=dmapp)
# Newly supplied IDI1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_idi1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as idi1_location
from runs.nuclear_inventory import cell as idi1_inventory
from runs.contributions.l09_turnover import Access as idi1_access
idi1_unloaded = idi1_inventory.stock(idi1_location, "idi1_unloaded", U)
idi1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route, Access(pool=dmapp).named("cytosolic_dmapp_access"),
    synthesis(idi1_unloaded, 0.05 * U / T, source="Assume balanced delivery at unit active stock."),
    degradation(idi1_unloaded, idi1_retirement, source="Assume 20 T mean lifetime as in mevalonate supply."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start[idi1_unloaded] = 0 * U
parts = (*parts,
    idi1_access(pool=idi1_unloaded).named("bl_idi1_unloaded_access"),
    idi1_access(pool=active).named("bl_idi1_competent_access"),
)
