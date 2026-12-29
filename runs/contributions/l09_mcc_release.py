"""R-HSA-174238, PMID 11535616. Reverse the two assembly
steps of l08_mad2l1 in the absence of sustained checkpoint input.
Use its two-CDC20 convention. Return intact APC-CDC20 plus MCC,
then allow soluble MCC to expose the existing MAD2-CDC20 pair to
p31/TRIP13. ANAPC15-mediated tagging remains a competing fate.
"""
from cellmodel import Component, Quantity, Stock, T, cycle, form, move, parameter, reads_amount, U
from runs.contributions.l08_mad2l1 import held, active, checkpoint, partners, pair


class CheckpointRelease(Component):
    source = (
        "Assume intact MCC exchange is slower than the 0.5/T "
        "SUMO-APC4 escape in l09_anapc4. Choose half that rate, "
        "then 0.5/T for soluble partner exchange. These are effective "
        "off-rates. ATP-dependent MAD2 opening stays in l08_mad2l1bp."
    )
    inhibited: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    mcc: Stock = reads_amount(U)
    bub: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    disengage = parameter(0.25 / T, nonnegative=True)
    separate = parameter(0.5 / T, nonnegative=True)
    activate = cycle(rate=disengage * inhibited,
                     per_cycle=[move(1, inhibited, competent), form(1, mcc)], publish_extent=True)
    exchange = cycle(rate=separate * mcc,
                     per_cycle=[move(1, mcc, closed), form(1, bub)], publish_extent=True)


parts: tuple[Component, ...] = (
    CheckpointRelease(inhibited=held, competent=active, mcc=checkpoint, bub=partners, closed=pair),
)
start: dict[Stock, Quantity] = {}
