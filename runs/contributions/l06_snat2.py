"""Human-GEM 2.2 MAR05148 is already TARS1 in l05_tars1. Compare
charging and delivery to the waiting cohort with equal bath Thr and
different available sodium. Count Thr inside and outside, charged and
delivered, plus YRDC and SDS use. Each entry brings one sodium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_yrdc import thr
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ThrUptake(Component):
    source = (
        "Human SLC38A2 Q96QD8 PMID 10930503 and 15774260, 1:1 Na "
        "symport. IUPHAR SLC38 family substrate ranking places Thr "
        "among weaker SNAT2 substrates. Assume isolated inward pulse "
        "with favorable voltage and pH. Borrow SNAT1 0.3/T maximum at "
        "3 U external Na and assume 1 U Thr half response."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    enter = cycle(rate=turnover * carrier * bath / (1 * U + bath) * sodium / (3 * U),
                  per_cycle=[move(1, bath, inside), move(1, sodium, cyt)], publish_extent=True)


active = cell.stock(cytosol, "surface_snat2", U)
outside = cell.stock(cytosol, "threonine_outside", U)
parts: tuple[Component, ...] = (
    ThrUptake(carrier=active, bath=outside, inside=thr, sodium=sodium_out, cyt=sodium_in),
    synthesis(active, 0.1 * U / T, source="Assume steady delivery at 1 U carrier."),
    degradation(active, 0.1 / T, source="Borrow SNAT1 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, outside: 0 * U}
