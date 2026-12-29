"""Compare ACSL4 and ALOX12 access at matched arachidonate with
optional CYP4F2 expression. Retain all 20 carbons through the diacid.
The coupled P450 turnover consumes NADPH and oxygen. Each subsequent
oxidation returns one cytosolic NADH. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_por as er
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l11_alox12 import acid
from runs.contributions.l11_esd import adh5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OmegaHydroxylation(er.SterolHydroxylation):
    source = (
        "PMC5619976 human renal arachidonate metabolism. Select "
        "ER CYP4F2 with POR at low combined P450 occupancy. Borrow "
        "CYP8B1 0.5 U lipid midpoint and 1/T ceiling as placeholders."
    )


class TerminalOxidation(Component):
    source = (
        "MAR20008 RHEA:39800. PMID 16081420 purified human class III "
        "alcohol dehydrogenase (ADH5) accepts 20-HETE. Assign second "
        "oxidation to the same enzyme conditionally per MAR20006. "
        "Assume common 1 U midpoints, 1/T maximum and negligible "
        "simultaneous formaldehyde adduct occupancy."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1/T, nonnegative=True)
    _rate = turnover * enzyme * donor / (1*U + donor) / (1*U + alcohol + aldehyde)
    first = cycle(rate=_rate * alcohol,
                  per_cycle=[move(1, alcohol, aldehyde), move(1, donor, spent)], publish_extent=True)
    second = cycle(rate=_rate * aldehyde,
                   per_cycle=[move(1, aldehyde, product), move(1, donor, spent)], publish_extent=True)


active, hete, aldehyde, diacid = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "er_active_cyp4f2", "20_hete", "20_oxo_eicosatetraenoate", "5_8_11_14_eicosatetraenedioate",
))
parts: tuple[Component, ...] = (
    OmegaHydroxylation(por=er.active, cyp=active, substrate=acid, product=hete,
                       reductant=er.nadph, oxidized=er.nadp, oxygen=er.oxygen),
    TerminalOxidation(enzyme=adh5, alcohol=hete, aldehyde=aldehyde, product=diacid,
                      donor=nad, spent=nadh).named("hete20_terminaloxidation"),
    synthesis(active, 0 * U/T, source="Conditional renal ER P450 maturation."),
    degradation(active, 0.05/T, source="Assume 20 T lifetime versus 1 T turnover."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
