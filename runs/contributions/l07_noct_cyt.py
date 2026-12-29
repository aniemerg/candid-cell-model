"""R-HSA-9859871. Split existing NOCT delivery by localization.

PMIDs 32839274 and 31147539, human cell localization and NADP(H)
phosphatase data. Compare 0 and 0.5 cytosolic fraction while holding
the CLOCK-induced total delivery fixed. Matrix supply remains the
single baseline. The fraction absorbs tissue-dependent processing.
The initial matrix pool is already imported.

Borrow purified enzyme relative efficiencies 78:265 (PMC13340911
Fig 1C) and l03_noct competition law for cytosolic forms. Both products
feed LDH while competing with NADP(H)-dependent oxidoreductases.
Conserve NAD+ plus NADP+ and NADH plus NADPH separately in these
two hydrolyses, returning one phosphate each.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow, form, move, parameter, reads_amount, reads_flow
from runs.contributions import l07_noct as gene
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class NoctPartition(Component):
    source = "Retain twofold CLOCK induction ceiling and 0.001 U message midpoint."
    incoming: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    fraction = parameter(0, within=(0, 1))
    _total = gene.supply.rate * (1 + message / (0.001 * U + message))
    matrix_delivery = control(target=incoming, replace=(1 - fraction) * _total)
    cytosolic_delivery = flow(source=external("implicit_protein_supply"), target=local,
                              rate=fraction * _total, publish_total=True)


class CytosolicNoct(Component):
    source = "Borrow matrix 0.1/T turnover and 1 U NADPH half saturation. Buffer water and Mg."
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    plus: Stock = reads_amount(U)
    hydride: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    relative = parameter(78 / 265, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + reduced + relative * oxidized)
    oxidized_loss = cycle(rate=_rate * relative * oxidized,
                           per_cycle=[move(1, oxidized, plus), form(1, phosphate)], publish_extent=True)
    reduced_loss = cycle(rate=_rate * reduced,
                          per_cycle=[move(1, reduced, hydride), form(1, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_noct", U)
parts: tuple[Component, ...] = (
    NoctPartition(incoming=gene.supply.produce, message=gene.message, local=active),
    degradation(active, 0.05 / T, source="Borrow imported NOCT 20 T lifetime."),
    CytosolicNoct(enzyme=active, oxidized=nadp, reduced=nadph, plus=nad, hydride=nadh, phosphate=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U}
