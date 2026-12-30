"""ER MINPP1 converts positional inositol phosphate isomers.

Q9UNW1, PMID 36589890. The alternative 4-phosphate removal from IP6 competes with 3-phosphate removal. Keep the 12356 series separate from 12456.
Each hydrolysis releases one Pi into the G6PT exchange pool. Count
one ring with its pre-cleavage phosphate count in each occupied site.
Only the free enzyme participates in the other MINPP1 reactions and
undergoes the original l06_minpp1 turnover. No new enzyme is supplied.

For substrate S and bound state B the rates below imply
dB/dt = (k + off/K) E_free S - (off + k K) B.
The rapid-binding limit is B = E_free S/K, so all added substrates
compete through E_free = E_total / (1 + sum(S_i / K_i)). The dilute
limit of product formation is k E_free S. This retains the selected
efficiencies without assigning each route a full enzyme population.
The 12/T allocation ceiling on escape plus processing exceeds their
largest default combined rate of 11/T. Water and protons are buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_minpp1 import minpp1, pi
from runs.contributions.l10_minpp1 import ip6 as initial_ring
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalRingHydrolysis(Component):
    source = (
        "Q9UNW1, PMID 36589890. Assumed dilute coefficients in 1/(U T) "
        "relative to l10_minpp1. Use 1/T dissociation and "
        "1 U effective midpoint for competing substrates. "
        "These are assumptions for this isomer series. No luminal "
        "concentration calibration or cytosolic import is inferred."
    )
    enzyme: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ip6: Stock = reads_amount(U)
    ip12356: Stock = reads_amount(U)
    ip1236: Stock = reads_amount(U)
    ip123: Stock = reads_amount(U)
    bound_ip6: Stock = reads_amount(U)
    bound_ip12356: Stock = reads_amount(U)
    bound_ip1236: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    off = parameter(1 / T, nonnegative=True)
    # RHEA:20960
    k1 = parameter(1 / (U * T), nonnegative=True)
    bind1 = cycle(
        rate=(k1 + off / half) * enzyme * ip6,
        per_cycle=[move(1, enzyme, bound_ip6), spend(1, ip6)],
    )
    escape1 = cycle(
        rate=off * bound_ip6,
        per_cycle=[move(1, bound_ip6, enzyme), form(1, ip6)],
    )
    step1 = cycle(
        rate=k1 * half * bound_ip6,
        per_cycle=[move(1, bound_ip6, enzyme), form(1, ip12356), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77111
    k2 = parameter(0.5 / (U * T), nonnegative=True)
    bind2 = cycle(
        rate=(k2 + off / half) * enzyme * ip12356,
        per_cycle=[move(1, enzyme, bound_ip12356), spend(1, ip12356)],
    )
    escape2 = cycle(
        rate=off * bound_ip12356,
        per_cycle=[move(1, bound_ip12356, enzyme), form(1, ip12356)],
    )
    step2 = cycle(
        rate=k2 * half * bound_ip12356,
        per_cycle=[move(1, bound_ip12356, enzyme), form(1, ip1236), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77123
    k3 = parameter(0.25 / (U * T), nonnegative=True)
    bind3 = cycle(
        rate=(k3 + off / half) * enzyme * ip1236,
        per_cycle=[move(1, enzyme, bound_ip1236), spend(1, ip1236)],
    )
    escape3 = cycle(
        rate=off * bound_ip1236,
        per_cycle=[move(1, bound_ip1236, enzyme), form(1, ip1236)],
    )
    step3 = cycle(
        rate=k3 * half * bound_ip1236,
        per_cycle=[move(1, bound_ip1236, enzyme), form(1, ip123), form(1, phosphate)],
        publish_extent=True,
    )


ip12356 = cell.stock(cytosol, "er_ins_12356_p5", U)
ip1236 = cell.stock(cytosol, "er_ins_1236_p4", U)
ip123 = cell.stock(cytosol, "er_ins_123_p3", U)
bound_ip6 = cell.stock(cytosol, "er_minpp1_bound_ip6", U)
bound_ip12356 = cell.stock(cytosol, "er_minpp1_bound_ip12356", U)
bound_ip1236 = cell.stock(cytosol, "er_minpp1_bound_ip1236", U)
route = LuminalRingHydrolysis(
    enzyme=minpp1, phosphate=pi, ip6=initial_ring,
    ip12356=ip12356, ip1236=ip1236, ip123=ip123,
    bound_ip6=bound_ip6,
    bound_ip12356=bound_ip12356,
    bound_ip1236=bound_ip1236,
).named("met_minpp1_12356")
parts: tuple[Component, ...] = (
    route,
    Access(pool=bound_ip6, ceiling=12 / T).named("met_minpp1_bound_ip6_access"),
    Access(pool=bound_ip12356, ceiling=12 / T).named("met_minpp1_bound_ip12356_access"),
    Access(pool=bound_ip1236, ceiling=12 / T).named("met_minpp1_bound_ip1236_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (
        ip12356, ip1236, ip123,
        bound_ip6, bound_ip12356, bound_ip1236,
    )
}
