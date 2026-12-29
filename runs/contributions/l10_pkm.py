"""Human-GEM MAR04421. At matched ENO1 supply and dADP from RNR,
more PKM1 can feed RRM1 feedback without NDP kinase ATP expenditure.
Count one pyruvate per transfer to either nucleotide and conserve
each adenylate family separately. Use an optional muscle cohort,
distinct from the existing PKLR activity in l10_pyruvate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_pyruvate import pep, pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MusclePepTransfer(Component):
    source = (
        "P14618 RHEA:30729. Rabbit muscle dADP use (P1506 product "
        "information, Sigma) and PKM1 ADP preference (Israelsen and "
        "Vander Heiden, Semin Cell Dev Biol 2015). Assume tenfold "
        "weaker dADP binding, common 1 U ADP and PEP scales and 1/T "
        "per competent site. Buffer Mg, K and protons."
    )
    sites: Stock = reads_amount(U)
    pep: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    dadp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    relative = parameter(0.1, nonnegative=True)
    _capacity = maximum * sites * pep / (1 * U + pep)
    _rate = _capacity / (1 * U + adp + relative * dadp)
    ribo = cycle(rate=_rate * adp, per_cycle=[move(1, pep, pyruvate), move(1, adp, atp)],
                 publish_extent=True)
    deoxy = cycle(rate=_rate * relative * dadp,
                  per_cycle=[move(1, pep, pyruvate), move(1, dadp, datp)], publish_extent=True)


active = cell.stock(cytosol, "active_pkm1_sites", U)
route = MusclePepTransfer(sites=active, pep=pep, pyruvate=pyruvate, adp=adp_c,
                          atp=atp_c, dadp=dadp, datp=datp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional PKM1 tetramer site pulse."),
    degradation(active, 0.05 / T, source="Borrow muscle PGAM2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
