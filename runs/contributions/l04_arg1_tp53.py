"""R-HSA-9959857, doi:10.1038/s41586-019-0996-7. Transfer
the sign of human cell-line p53 regulation to an ARG1-positive
cohort. R-HSA-9959871 identifies one p53 tetramer per occupied
site. Assume half transcription on occupied sites. Use common
message loss and keep the existing protein supply as the sole
translation and metal-loading process. Assume buffered Pol II
and ribosomes as in that basal supply.

At 0.001 U free sites calibrate 0.0125 U/T message arrival to
maintain 0.05 U functional RNA at 0.25/T shortening. One mature
chain equivalent per RNA per T then recovers basal 0.05 U/T.

Compare at fixed arginine input with and without competent p53.
Count bound in site and p53 totals. Follow free arginine, urea
and charged tRNA through the existing RARS1 competition.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, external, flow, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l06_arg1 as arg, l07_jup as sf, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class ArgRepression(Component):
    source = "Assume rapid export and 4 T functional message lifetime as for ACTB."
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    output = parameter(12.5 / T, nonnegative=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=output * (vacant + 0.5 * occupied), publish_total=True)
    translate = control(target=supply, replace=supply.baseline * message / (0.05 * U))


vacant = cell.stock(nucleus, "arg1_vacant", U)
bound = cell.stock(nucleus, "arg1_tp53", U)
message = cell.stock(cytosol, "arg1_mrna", U)
inactive = cell.stock(cytosol, "arg1_inactive_mrna", U)
supply = next(p for p in arg.parts if isinstance(p, Synthesis) and p.protein.key == arg.arg1.key)
parts: tuple[Component, ...] = (
    sf.SFNBinding(free=sf.p53, vacant=vacant, bound=bound,
                  opened=ac.opened, closed=ac.closed).named("arg1_p53_binding"),
    ArgRepression(vacant=vacant, occupied=bound, message=message, supply=supply.produce),
    tr.MessageDecay(message=message, inactive=inactive).named("arg1_decay"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0.05 * U, inactive: 0 * U}

