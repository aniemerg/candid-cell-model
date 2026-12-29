"""R-HSA-1017228, PMID 19616933. Select recoverable Glc1Man9
clients among UGGT2 products. Assume reglucosylation at the ERQC
boundary and net redistribution within the ER, no vesicle charge.
Use CANX as one lectin alternative. R-HSA-548890
and PMID 10929008 motivate the final GANAB-PRKCSH step. Assume
lectin departure before hydrolysis. Reserve one hydrolase per
chain until cleavage, delaying processing of l02_loop_ganab clients. After one pass retain the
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
        "l06_canx. Borrow l02_loop_ganab capture 1/(U T) and "
        "processing 1/T. Water and calcium buffered."
    )
    segregated: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    lectin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    redistribute = flow(source=segregated, target=lumen, rate=transit * segregated, publish_total=True)
    bind = cycle(rate=capture * lumen * lectin,
                 per_cycle=[move(1, lumen, bound), spend(1, lectin)], publish_extent=True)
    depart = cycle(rate=release * bound, per_cycle=[move(1, bound, after), form(1, lectin)])
    reserve = cycle(rate=activity * hydrolase * after,
                    per_cycle=[move(1, after, engaged), spend(1, hydrolase)])
    trim = cycle(rate=cleavage * engaged,
                 per_cycle=[move(1, engaged, product), form(1, sugar), form(1, hydrolase)],
                 publish_extent=True)


lumen, bound, after, engaged, product = states = tuple(
    cell.stock(cytosol, "er_uggt2_" + label, U)
    for label in ("returned_glc1m9", "canx_glc1m9", "released_glc1m9", "ganab_glc1m9", "after_pass_m9")
)
route = ERQCReturn(segregated=modified, lumen=lumen, lectin=canx, bound=bound,
                   after=after, engaged=engaged, hydrolase=enzyme, sugar=glucose, product=product)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
