"""Reactome 99 R-HSA-9969529. Resolve one ATP turnover per event
on a DNAAF11 relay dimer, leaving the second site implicit. Retain
direct separation in l12_dnaaf11. Yeast nucleotide exchange experiments
(doi:10.1038/s41467-023-38230-0) caution against obligatory hydrolysis
for reopening. The delay and timing of factor release are assumptions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dnaaf11 import paired, relay
from runs.contributions.l12_fkbp8 import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChaperoneExchange(Component):
    source = (
        "At 1 U ATP assume hydrolysis competes equally with direct separation "
        "at 1/T. Allow up to twice the relay stock per T. Release the pair "
        "on hydrolysis and keep the FKBP8-loaded dimer unavailable for "
        "another handoff until ADP leaves after an assumed mean 1 T."
    )
    occupied: Stock = reads_amount(U)
    factors: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=limit * occupied, grant=proportional)
    turnover = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * occupied * atp,
                      per_cycle=[move(1, occupied, waiting), form(1, factors),
                                 move(1, atp, pi)], publish_extent=True)
    reopen = cycle(rate=exchange * waiting,
                   per_cycle=[move(1, waiting, ready), form(1, adp)])


# Each waiting unit contains two HSP90AA1, two FKBP8 and one adenylate.
waiting = cell.stock(cytosol, "hsp90_dimer_fkbp8_adp", U)
exchange = ChaperoneExchange(occupied=relay, factors=paired, waiting=waiting,
                             ready=loaded, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (exchange,)
start: dict[Stock, Quantity] = {waiting: 0 * U}
