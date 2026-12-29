"""The translation product carries one tracked Glc3Man9GlcNAc2 glycan.
Compare G2 delivery and subsequent CANX capture at equal translation.
The two glucosidases together return three luminal glucose per full pass.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_adpgk import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FirstGlucoseRemoval(Component):
    source = (
        "Reactome R-HSA-9932344 ER MOGS cleavage of outer glucose. "
        "Assume buffered water and a single sentinel glycan per CDH1. "
        "Match glucosidase II illustrative 1/T turnover and 1 U half response."
    )
    enzyme: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=turnover * enzyme * initial / (1 * U + initial),
                per_cycle=[move(1, initial, trimmed), form(1, sugar)], publish_extent=True)


active = cell.stock(cytosol, "er_active_mogs", U)
glycosylated = cell.stock(cytosol, "er_glc3man9_cdh1", U)
diglucosylated = cell.stock(cytosol, "er_glc2man9_cdh1", U)
parts: tuple[Component, ...] = (
    FirstGlucoseRemoval(enzyme=active, initial=glycosylated, trimmed=diglucosylated, sugar=glucose),
    synthesis(active, 0.1 * U / T, source="Assume steady 1 U MOGS delivery balance."),
    degradation(active, 0.1 / T, source="Borrow glucosidase II 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 1 * U, glycosylated: 0 * U, diglucosylated: 0 * U}
