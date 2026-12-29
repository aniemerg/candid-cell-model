"""Human-GEM MAR20136 SLC25A36. PMID 25320081 human
reconstitution supports pyrimidine exchange. Borrow this model's
specific dCMP and dCTP (MAR20134) pairs and reversibility, with no assumption that the
reported CTP self-exchange rates apply. Reuse the carrier of
l03_slc25a36. Omit electrogenic costs at fixed membrane conditions.

Compare mitochondrial RNA incorporation during matched CTP pulses
with varied TK2 deoxycytidine input. Every CTP delivered removes
one matrix dCMP, dCTP or dGMP. MAR20142 selects dGMP from the
guanine nucleotide class transported in PMID 25320081. Compare
cytosolic GUK1 supply as DGUOK flux varies. Reverse exchange can supply POLG from
cytosolic dCTP, drawing from the DCTD activator pool. Balance
ribo- and deoxynucleotides separately with their conversions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp as cyt, dctp
from runs.contributions.l03_polg2 import dctp as matrix_dctp
from runs.contributions.l06_dguok import dgmp as matrix_dgmp
from runs.contributions.l10_dck import dgmp
from runs.contributions.l09_turnover import Access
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
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * carrier / (1 + cmp / (1 * U))
    _rate = _available / (1 * U + ci + di + ti + gi) / (1 * U + co + do + to + go)
    release_dgmp = cycle(rate=_rate * co * gi, per_cycle=[move(1, co, ci), move(1, gi, go)], publish_extent=True)
    import_dgmp = cycle(rate=_rate * ci * go, per_cycle=[move(1, ci, co), move(1, go, gi)], publish_extent=True)
    release_dctp = cycle(rate=_rate * co * ti, per_cycle=[move(1, co, ci), move(1, ti, to)], publish_extent=True)
    import_dctp = cycle(rate=_rate * ci * to, per_cycle=[move(1, ci, co), move(1, to, ti)], publish_extent=True)
    deliver = cycle(rate=_rate * co * di, per_cycle=[move(1, co, ci), move(1, di, do)], publish_extent=True)
    return_ctp = cycle(rate=_rate * ci * do, per_cycle=[move(1, ci, co), move(1, do, di)], publish_extent=True)


route = PyrimidineSwap(carrier=active, cmp=cmp_m, ci=ctp_m, co=ctp, di=dcmp, do=cyt,
                       ti=matrix_dctp, to=dctp, gi=matrix_dgmp, go=dgmp)
parts: tuple[Component, ...] = (
    route, Access(pool=matrix_dctp).named("matrix_dctp_access"),
    Access(pool=dgmp).named("cytosolic_dgmp_access"),
)
start: dict[Stock, Quantity] = {}
