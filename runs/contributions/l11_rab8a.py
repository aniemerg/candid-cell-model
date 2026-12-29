"""Optional JFC1-accessible Rab8A fraction in a compatible epithelial pulse.

Compare delivery of preciliary PKD2 and Rab3IP exchange with EPI64
absent. Count bound in JFC1 and GTP-Rab8A totals. Hydrolysis releases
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
        "P61006 RHEA:19669 and PMC3279397 support a model of JFC1 "
        "recruitment of Rab8A-GTP for EPI64 deactivation. Assume free "
        "EPI64 access, one JFC1 per Rab and a shared accessible pool "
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
    gap: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    choice = share(bound, capacity=ceiling * bound, grant=proportional)
    capture = cycle(rate=binding * active * jfc,
                    per_cycle=[move(1, active, bound), spend(1, jfc)])
    escape = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, active), form(1, jfc)])
    hydrolyze = cycle(rate=activity * bound * gap,
                      per_cycle=[move(1, bound, resting), form(1, jfc), form(1, pi)],
                      publish_extent=True)


jfc = cell.stock(cytosol, "available_jfc1", U)
bound = cell.stock(cytosol, "jfc1_rab8a_gtp", U)
route = RabEightCapture(active=active, resting=resting, jfc=jfc, bound=bound, gap=free, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {jfc: 0 * U, bound: 0 * U}
