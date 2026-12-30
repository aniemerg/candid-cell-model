"""ER MINPP1 converts positional inositol phosphate isomers.

Q9UNW1, PMID 36589890. Continue from the 3-phosphate removal product. IP5 positional isomers lead to different pathways.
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
from runs.contributions.l10_minpp1 import ip5 as initial_ring
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalRingHydrolysis(Component):
    source = (
        "Q9UNW1, PMID 36589890. Assumed dilute coefficients in 1/(U T) "
        "relative to l10_minpp1. Use 1/T dissociation and "
        "10 U effective midpoint for low occupancy at unit inputs. "
        "These are assumptions for this isomer series. No luminal "
        "concentration calibration or cytosolic import is inferred."
    )
    enzyme: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ip12456: Stock = reads_amount(U)
    ip1256: Stock = reads_amount(U)
    ip126: Stock = reads_amount(U)
    ip12: Stock = reads_amount(U)
    ip2: Stock = reads_amount(U)
    bound_ip12456: Stock = reads_amount(U)
    bound_ip1256: Stock = reads_amount(U)
    bound_ip126: Stock = reads_amount(U)
    bound_ip12: Stock = reads_amount(U)
    half = parameter(10 * U, within=(0.001, 1000))
    off = parameter(1 / T, nonnegative=True)
    # RHEA:77115
    k1 = parameter(1 / (U * T), nonnegative=True)
    bind1 = cycle(
        rate=(k1 + off / half) * enzyme * ip12456,
        per_cycle=[move(1, enzyme, bound_ip12456), spend(1, ip12456)],
    )
    escape1 = cycle(
        rate=off * bound_ip12456,
        per_cycle=[move(1, bound_ip12456, enzyme), form(1, ip12456)],
    )
    step1 = cycle(
        rate=k1 * half * bound_ip12456,
        per_cycle=[move(1, bound_ip12456, enzyme), form(1, ip1256), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77119
    k2 = parameter(0.5 / (U * T), nonnegative=True)
    bind2 = cycle(
        rate=(k2 + off / half) * enzyme * ip1256,
        per_cycle=[move(1, enzyme, bound_ip1256), spend(1, ip1256)],
    )
    escape2 = cycle(
        rate=off * bound_ip1256,
        per_cycle=[move(1, bound_ip1256, enzyme), form(1, ip1256)],
    )
    step2 = cycle(
        rate=k2 * half * bound_ip1256,
        per_cycle=[move(1, bound_ip1256, enzyme), form(1, ip126), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77131
    k3 = parameter(0.25 / (U * T), nonnegative=True)
    bind3 = cycle(
        rate=(k3 + off / half) * enzyme * ip126,
        per_cycle=[move(1, enzyme, bound_ip126), spend(1, ip126)],
    )
    escape3 = cycle(
        rate=off * bound_ip126,
        per_cycle=[move(1, bound_ip126, enzyme), form(1, ip126)],
    )
    step3 = cycle(
        rate=k3 * half * bound_ip126,
        per_cycle=[move(1, bound_ip126, enzyme), form(1, ip12), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77135
    k4 = parameter(0.1 / (U * T), nonnegative=True)
    bind4 = cycle(
        rate=(k4 + off / half) * enzyme * ip12,
        per_cycle=[move(1, enzyme, bound_ip12), spend(1, ip12)],
    )
    escape4 = cycle(
        rate=off * bound_ip12,
        per_cycle=[move(1, bound_ip12, enzyme), form(1, ip12)],
    )
    step4 = cycle(
        rate=k4 * half * bound_ip12,
        per_cycle=[move(1, bound_ip12, enzyme), form(1, ip2), form(1, phosphate)],
        publish_extent=True,
    )


ip1256 = cell.stock(cytosol, "er_ins_1256_p4", U)
ip126 = cell.stock(cytosol, "er_ins_126_p3", U)
ip12 = cell.stock(cytosol, "er_ins_12_p2", U)
ip2 = cell.stock(cytosol, "er_ins_2_p1", U)
bound_ip12456 = cell.stock(cytosol, "er_minpp1_bound_ip12456", U)
bound_ip1256 = cell.stock(cytosol, "er_minpp1_bound_ip1256", U)
bound_ip126 = cell.stock(cytosol, "er_minpp1_bound_ip126", U)
bound_ip12 = cell.stock(cytosol, "er_minpp1_bound_ip12", U)
route = LuminalRingHydrolysis(
    enzyme=minpp1, phosphate=pi, ip12456=initial_ring,
    ip1256=ip1256, ip126=ip126, ip12=ip12, ip2=ip2,
    bound_ip12456=bound_ip12456,
    bound_ip1256=bound_ip1256,
    bound_ip126=bound_ip126,
    bound_ip12=bound_ip12,
).named("met_minpp1_12456")
parts: tuple[Component, ...] = (
    route,
    Access(pool=bound_ip12456, ceiling=12 / T).named("met_minpp1_bound_ip12456_access"),
    Access(pool=bound_ip1256, ceiling=12 / T).named("met_minpp1_bound_ip1256_access"),
    Access(pool=bound_ip126, ceiling=12 / T).named("met_minpp1_bound_ip126_access"),
    Access(pool=bound_ip12, ceiling=12 / T).named("met_minpp1_bound_ip12_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (
        ip1256, ip126, ip12, ip2,
        bound_ip12456, bound_ip1256, bound_ip126, bound_ip12,
    )
}
