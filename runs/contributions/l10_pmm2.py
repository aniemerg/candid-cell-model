"""Glucose phosphates compete for primed PMM2 in the MPI branch.

Compare GDP-mannose charging at equal M6P and varying G1P with PMM1
absent. Scale both existing PMM2 flows by the same free-site fraction
so their isolated equilibrium stays at unity. G1P and G6P interconvert
without changing the combined glucose or phosphate count.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_agl import g6p
from runs.contributions.l12_mpi import one, six, pmm, route


class PmmTwoPartition(Component):
    source = (
        "O15305 RHEA:11140, PMID 16540464. Use human PMM2 apparent Km "
        "16 micromolar alpha-Man1P and 13.5 micromolar alpha-Glc1P, "
        "distinct from PMM1. Borrow l10_pmm1 scale 7.5 micromolar/U. "
        "Assume rapid anomer exchange, matched affinity for each 6-P, "
        "saturating priming and Mg. Keep existing dilute mannose hazard "
        "1/T at 1 U enzyme and assume tenfold lower glucose hazard with "
        "10:1 G6P/G1P equilibrium as in l10_pmm1."
    )
    enzyme: Stock = reads_amount(U)
    m1: Stock = reads_amount(U)
    m6: Stock = reads_amount(U)
    g1: Stock = reads_amount(U)
    g6: Stock = reads_amount(U)
    to_one: Flow = reads_flow(U / T)
    to_six: Flow = reads_flow(U / T)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    _load = 1 + (m1 + m6) / ((16 / 7.5) * U) + (g1 + g6) / ((13.5 / 7.5) * U)
    prime = control(target=to_one, replace=to_one.baseline / _load)
    reverse = control(target=to_six, replace=to_six.baseline / _load)
    glucose = flow(source=g1, target=g6, rate=activity * enzyme * g1 / _load, publish_total=True)
    return_g = flow(source=g6, target=g1, rate=0.1 * activity * enzyme * g6 / _load, publish_total=True)


partition = PmmTwoPartition(enzyme=pmm, m1=one, m6=six, g1=g1p, g6=g6p,
                            to_one=route.prime, to_six=route.reverse)
parts: tuple[Component, ...] = (partition,)
start: dict[Stock, Quantity] = {}
