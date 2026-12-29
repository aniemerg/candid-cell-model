"""R-HSA-1017228, PMID 19616933. Select recoverable Glc1Man9
clients among UGGT2 products. Assume reglucosylation at the ERQC
boundary and net redistribution within the ER, no vesicle charge.
Use CANX as one lectin alternative. After one pass retain the
deglucosylated client without assigning folding success or ERAD.

Compare free CANX for CDH1 and M8B at matched UGGT2 substrate.
Count one CANX per held client and one terminal glucose until
glucosidase II releases it to the luminal ADPGK pool. Do not
introduce a second donor or release a second mannose.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_uggt2 import modified
from runs.contributions.l06_canx import canx, enzyme
from runs.contributions.l10_adpgk import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ERQCReturn(Component):
    source = (
        "Assume 1 T return, 1/(U T) capture and 1 T dwell as in "
        "l06_canx. Use low-load 1/(U T) trimming as for trace M8B "
        "in l10_uggt1. Water and calcium buffered."
    )
    segregated: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    lectin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    redistribute = flow(source=segregated, target=lumen, rate=transit * segregated, publish_total=True)
    bind = cycle(rate=capture * lumen * lectin,
                 per_cycle=[move(1, lumen, bound), spend(1, lectin)], publish_extent=True)
    depart = cycle(rate=release * bound, per_cycle=[move(1, bound, after), form(1, lectin)])
    trim = cycle(rate=activity * hydrolase * after,
                 per_cycle=[move(1, after, product), form(1, sugar)], publish_extent=True)


lumen, bound, after, product = states = tuple(
    cell.stock(cytosol, "er_uggt2_" + label, U)
    for label in ("returned_glc1m9", "canx_glc1m9", "released_glc1m9", "after_pass_m9")
)
route = ERQCReturn(segregated=modified, lumen=lumen, lectin=canx, bound=bound,
                   after=after, hydrolase=enzyme, sugar=glucose, product=product)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
