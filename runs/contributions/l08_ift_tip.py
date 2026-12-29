"""Keep arriving trains intact until tip disassembly.

Reactome R-HSA-5625421 and PMID 11285270, Chlamydomonas transport
phases. Extrapolate a discrete tip residence to this human cohort.
Compare KIF3 availability and entry to dynein turnaround at different
dwell times. Count intact distal trains once in all four inventories.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_turnaround import arriving
from runs.contributions.l08_dynein2 import tip
from runs.contributions.l08_ift_train import distal
from runs.contributions.l08_kif3 import motor
from runs.contributions.l11_cplane import slots


class IftTipDisassembly(Component):
    source = (
        "Assume a mean one-third T release delay on the scale of a "
        "single l01_turnaround processing step. Keep subsequent motor "
        "activation separate. Pool KIF3 and IFT-B recovery into release "
        "without an additional resolved return transit."
    )
    intact: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    dynein: Stock = reads_amount(U)
    rate_constant = parameter(3 / T, nonnegative=True)
    release = cycle(
        rate=rate_constant * intact,
        per_cycle=[spend(1, intact), form(1, kinesin), form(1, a), form(1, b), form(1, dynein)],
        publish_extent=True,
    )


route = IftTipDisassembly(intact=distal, kinesin=motor, a=tip, b=slots, dynein=arriving)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
