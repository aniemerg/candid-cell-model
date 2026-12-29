"""PP1:PPP1R10-dependent termination and polymerase recycling.

R-HSA-9970190 cites Washington et al. 2002 and Lee et al. 2010
(human PP1 and mouse CTD). Track one effective POLR2A Ser5 phosphate
on a supplied termination fraction. Assume PPP1CA can serve as the
catalytic isoform, with rapid nuclear entry and return mediated by
PNUTS association. Existing PPP1CA production and removal operate on
the free cytosolic stock. No SPT5 effect assumed. Site phosphorylation
is upstream with buffered donor, water implicit in dephosphorylation.

Enable by setting fraction to 0.1 and compare matched PP1 supply
at 0.1 vs 1 U PNUTS. The 3'-end pause follows productive elongation
and is separate from promoter-proximal pausing. Split completion into
direct recycling and delayed termination without changing total RNA
completion. Include terminating in the Pol II total and active complex
in both partner totals. Each modeled reset releases a phosphate.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, move, parameter, proportional, reads_amount, reads_flow, share, spend
from runs import accessibility as ac
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class TerminationReset(Component):
    source = (
        "R-HSA-9970190. Assume 1/T assembly and catalytic hazards at "
        "unit partners, 2 T mean complex residence like Pol II elongation. "
        "Use rapid nuclear phosphate exchange. Default retains the original "
        "unresolved recycling cohort, with no added PNUTS."
    )
    partner: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    terminating: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ordinary: Flow = reads_flow(U / T)
    fraction = parameter(0, within=(0, 1))
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    access = share(productive, capacity=ac.elongation.turnover * productive, grant=proportional)
    pair = cycle(
        rate=association * catalytic * partner,
        per_cycle=[spend(1, catalytic), spend(1, partner), form(1, active)],
    )
    split = cycle(
        rate=dissociation * active,
        per_cycle=[spend(1, active), form(1, catalytic), form(1, partner)],
    )
    bypass = control(target=ordinary, replace=ordinary.baseline * (1 - fraction))
    pause = flow(source=productive, target=terminating,
                 rate=fraction * ac.elongation.turnover * productive, publish_total=True)
    reset = cycle(
        rate=activity * active * terminating,
        per_cycle=[move(1, terminating, free), form(1, phosphate)],
        publish_extent=True,
    )


pnuts = cell.stock(nucleus, "available_ppp1r10", U)
active = cell.stock(nucleus, "ppp1ca_pnuts", U)
terminating = cell.stock(nucleus, "terminating_ser5p_pol_ii", U)
route = TerminationReset(partner=pnuts, catalytic=ppp1ca, active=active, productive=ac.productive,
                         terminating=terminating, free=ac.free, phosphate=phosphate_c,
                         ordinary=ac.elongation.recycle)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {pnuts: 0 * U, active: 0 * U, terminating: 0 * U}
