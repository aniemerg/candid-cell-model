"""Optional JFC1-accessible Rab8A fraction in a compatible epithelial pulse.

Compare delivery of preciliary PKD2 and Rab3IP exchange with EPI64
absent. Count ternary in JFC1, EPI64 and GTP-Rab8A totals.
Pair retains JFC1 and EPI64, bound retains JFC1 and GTP-Rab8A. Hydrolysis releases
one phosphate and GDP remains bound for reactivation. Intact opsin
carriers remain inaccessible until delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_rabin8 import active, resting
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_epi64 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabEightCapture(Component):
    source = (
        "R-HSA-8854209 P61006 RHEA:19669 and PMC3279397 support a model of JFC1 "
        "recruitment of Rab8A-GTP for EPI64 deactivation. Assume free "
        "EPI64 access, reversible assembly in either order and a 1:1:1 "
        "complex retaining the adaptor after hydrolysis. Share Rab "
        "with preciliary traffic. Restrict the preexisting pooled "
        "reset to free active Rab. Assume stable JFC1, 1 T capture "
        "and GAP reset at unit inputs, 2 T residence and two unit "
        "hazards of access. Keep total Rab fixed as in RAB3IP. "
        "Hepatocyte half-lives 58.703 and 54.046 h (PMID 29449567) "
        "lack a T conversion and ciliary context. Buffer water."
    )
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    jfc: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    choice = share(bound, capacity=ceiling * bound, grant=proportional)
    partners = share(jfc, capacity=ceiling * jfc, grant=proportional)
    pairs = share(pair, capacity=ceiling * pair, grant=proportional)
    turnover = parameter(3 / T, nonnegative=True)
    exits = share(ternary, capacity=turnover * ternary, grant=proportional)
    recruit = cycle(rate=binding * jfc * gap,
                    per_cycle=[move(1, jfc, pair), spend(1, gap)], publish_extent=True)
    release_gap = cycle(rate=release * pair, per_cycle=[move(1, pair, jfc), form(1, gap)])
    recruit_rab = cycle(rate=binding * active * pair, per_cycle=[move(1, pair, ternary), spend(1, active)])
    release_rab = cycle(rate=release * ternary, per_cycle=[move(1, ternary, pair), form(1, active)])
    dock = cycle(rate=binding * bound * gap, per_cycle=[move(1, bound, ternary), spend(1, gap)])
    leave = cycle(rate=release * ternary, per_cycle=[move(1, ternary, bound), form(1, gap)])
    capture = cycle(rate=binding * active * jfc,
                    per_cycle=[move(1, active, bound), spend(1, jfc)])
    escape = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, active), form(1, jfc)])
    hydrolyze = cycle(rate=activity * ternary,
                      per_cycle=[move(1, ternary, resting), form(1, pair), form(1, pi)],
                      publish_extent=True)


jfc = cell.stock(cytosol, "available_jfc1", U)
bound = cell.stock(cytosol, "jfc1_rab8a_gtp", U)
pair = cell.stock(cytosol, "jfc1_epi64", U)
ternary = cell.stock(cytosol, "jfc1_epi64_rab8a_gtp", U)
route = RabEightCapture(active=active, resting=resting, jfc=jfc, bound=bound, pair=pair, ternary=ternary, gap=free, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {pair: 0 * U, ternary: 0 * U, jfc: 0 * U, bound: 0 * U}
