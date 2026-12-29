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

PMC3093850 reports ARGLU1 binding MED1 and recruitment to pS2
in MCF-7 cells. Transfer direction to an optional normal ESR1 pulse.
Assume one accessible MED1 per docked Mediator. Estimate rapid 1:1
binding using the quadratic equilibrium in l04_taf15, borrowing its
illustrative 0.05 U dissociation constant. Free ARGLU1 equals total
minus occupied. Assume half of CoCoA-adjusted output depends on the
amount of occupied Mediator, half-maximal at 0.1 U. Compare TFF1
induction at equal ESR1 and different ARGLU1. No extra promoter.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions import l04_esr1 as er
from runs.contributions.l04_mediator_pic import docked
from runs.contributions.l04_taf15 import occupied
from runs.nuclear_inventory import cell, nucleus


class Tff1Coactivation(Component):
    source = "Q9P1Z2. Assume rapid noncooperative occupancy on p160-competent sites."
    cofactor: Stock = reads_amount(U)
    mediator: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    _occupied = occupied.of(factor, mediator)
    _support = 1 - 0.05 * U / (0.1 * U + _occupied)
    induction: Flow = reads_flow(U / T)
    dependent = parameter(0.5, within=(0, 1))
    regulate = control(
        target=induction,
        replace=induction.baseline * _support * (1 - dependent * (1 * U) / (1 * U + cofactor)),
    )


arglu1 = cell.stock(nucleus, "total_arglu1", U)
cocoa = cell.stock(nucleus, "available_calcoco1", U)
template = next(part for part in er.parts if isinstance(part, er.TFF1Induction))
activation = Tff1Coactivation(mediator=docked, factor=arglu1, cofactor=cocoa, induction=template.transcribe)
parts: tuple[Component, ...] = (activation,)
start: dict[Stock, Quantity] = {arglu1: 0.5 * U, cocoa: 1 * U}

