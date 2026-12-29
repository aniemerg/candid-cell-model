"""CALCOCO1 contribution within the ER-positive TFF1 cohort.

Q9P1Z2 and PMID 14690606 support p160-mediated recruitment and
positive regulation of endogenous estrogen-responsive transcription.
MCF-7 ChIP in PMC2562329 Fig 3E places CoCoA and p300 at pS2/TFF1.
Assume p160 available and fast CoCoA exchange relative to the modeled
ESR1 reset. Treat free CoCoA as buffered over one promoter cycle.
The 0.001 U site pool is small against the illustrative 1 U reservoir.

At equal positive ESR1 input compare 0 vs 1 U competent CoCoA.
Half the existing induction share is assumed independent of CoCoA,
the rest saturates at an assumed half-response of 1 U. Return unused
weight to implicit background transcription. No change in receptor,
site or p300 balances, no new Pol II completions or duplicate RNA.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions import l04_esr1 as er
from runs.nuclear_inventory import cell, nucleus


class Tff1Coactivation(Component):
    source = "Q9P1Z2. Assume rapid noncooperative occupancy on p160-competent sites."
    cofactor: Stock = reads_amount(U)
    induction: Flow = reads_flow(U / T)
    dependent = parameter(0.5, within=(0, 1))
    half = parameter(1 * U, positive=True)
    regulate = control(
        target=induction,
        replace=induction.baseline * (1 - dependent * half / (half + cofactor)),
    )


cocoa = cell.stock(nucleus, "available_calcoco1", U)
template = next(part for part in er.parts if isinstance(part, er.TFF1Induction))
activation = Tff1Coactivation(cofactor=cocoa, induction=template.transcribe)
parts: tuple[Component, ...] = (activation,)
start: dict[Stock, Quantity] = {cocoa: 1 * U}
