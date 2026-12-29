"""Human-GEM MAR20136 SLC25A36. PMID 25320081 human
reconstitution supports pyrimidine exchange. Borrow this model's
specific dCMP pair and reversibility, with no assumption that the
reported CTP self-exchange rates apply. Reuse the carrier of
l03_slc25a36. Omit electrogenic costs at fixed membrane conditions.

Compare mitochondrial RNA incorporation during matched CTP pulses
with varied TK2 deoxycytidine input. Every CTP delivered removes
one matrix dCMP and supplies cytosolic DCTD and CMPK1. Balance
ribo- and deoxynucleotides separately with their conversions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp as cyt
from runs.contributions.l03_slc25a36 import active, ctp, ctp_m, cmp_m
from runs.contributions.l05_tk2 import dcmp


class PyrimidineSwap(Component):
    source = (
        "Assume equal volumes and symmetric exchange, with 1/T "
        "maximum at saturating substrates and 1 U midpoints. Give "
        "the established CMP route priority by reducing accessible "
        "sites as matrix CMP rises. Restrict to dilute CMP."
    )
    carrier: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * carrier / (1 + cmp / (1 * U)) / (1 * U + ci + di) / (1 * U + co + do)
    deliver = cycle(rate=_rate * co * di, per_cycle=[move(1, co, ci), move(1, di, do)], publish_extent=True)
    return_ctp = cycle(rate=_rate * ci * do, per_cycle=[move(1, ci, co), move(1, do, di)], publish_extent=True)


route = PyrimidineSwap(carrier=active, cmp=cmp_m, ci=ctp_m, co=ctp, di=dcmp, do=cyt)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
