"""MAR01741 substrate entry. Compare classical cholate precursor
formation at equal HSD3B7 and AKR abundance with a 24S oxysterol
pulse. Count an intact C27 throughout. CYP39A1 uses NADPH and O2,
HSD3B7 supplies NADH, then each ring reduction uses one NADPH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount
from runs.contributions import l03_por as er, l11_hsd3b7 as hsd
from runs.contributions.l06_akr1d1 import diol_24s
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SideChainSterolEntry(er.SterolHydroxylation):
    source = (
        "PMC4422175 CYP39A1 7alpha hydroxylation of 24S sterol. "
        "Assume hepatic access after uptake. Borrow CYP8B1 ER POR "
        "coupling and 1/T turnover with dilute combined P450 occupancy."
    )


class OxysterolConversion(Component):
    source = (
        "UniProt Q9H2F3 human 7alpha,24S substrate. Borrow l11_hsd3b7 "
        "0.458 U NAD+ and 0.5 U sterol scales, 1/T maximum. Assign "
        "only capacity outside classical sterol binding. Buffer H+."
    )
    enzyme: Stock = reads_amount(U)
    priority: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    _sites = enzyme * hsd.reaction.sterol_half / (hsd.reaction.sterol_half + priority)
    convert = cycle(rate=hsd.reaction.turnover * _sites * sterol / (hsd.reaction.sterol_half + sterol)
                    * donor / (hsd.reaction.nad_half + donor),
                    per_cycle=[move(1, sterol, product), move(1, donor, spent)], publish_extent=True)


active, sterol, intermediate = (cell.stock(cytosol, name, U) for name in (
    "er_active_cyp39a1", "24s_hydroxycholesterol", "7alpha_24s_dihydroxycholesterol",
))
parts: tuple[Component, ...] = (
    SideChainSterolEntry(por=er.active, cyp=active, substrate=sterol, product=intermediate,
                         reductant=er.nadph, oxidized=er.nadp, oxygen=er.oxygen),
    OxysterolConversion(enzyme=hsd.active, priority=hsd.substrate, sterol=intermediate,
                        product=diol_24s, donor=hsd.nad, spent=hsd.nadh),
    synthesis(active, 0 * U/T, source="Optional ER CYP39A1 delivery."),
    degradation(active, 0.1/T, source="Borrow HSD3B7 effective lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, sterol: 0 * U, intermediate: 0 * U}
