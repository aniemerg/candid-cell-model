"""Resolve adult endplate receptor assembly from unmatched chains.

Vary delta at fixed alpha1, beta1 and epsilon. Follow existing ACh
occupation, potassium efflux and sodium influx. Supply raw subunits
instead of seeding the matched partner sets in l11_chrne. Count one
delta in its dimer and each mature receptor. Each dimer holds one
alpha1 and each mature receptor two. Include both open and closed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_chrne import epsilon, closed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndplatePartners(Component):
    source = (
        "Q07001. PMID 1712080, mouse adult receptor assembly via "
        "alpha-epsilon and alpha-delta intermediates. Borrow for human "
        "muscle. Assume stable heterodimers, rapid beta1 incorporation "
        "and forward transport pooled with pentamer completion. Use "
        "1 T unit encounters as for l11_chrne, 2/T alpha and epsilon "
        "access. Follow existing fixed driving directions for Na and K."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    epsilon: Stock = reads_amount(U)
    ad: Stock = reads_amount(U)
    ae: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    alpha_access = share(alpha, capacity=ceiling * alpha, grant=proportional)
    epsilon_access = share(epsilon, capacity=ceiling * epsilon, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    pair_delta = cycle(rate=association * alpha * delta,
                       per_cycle=[spend(1, alpha), spend(1, delta), form(1, ad)])
    pair_epsilon = cycle(rate=association * alpha * epsilon,
                         per_cycle=[spend(1, alpha), spend(1, epsilon), form(1, ae)])
    deliver = cycle(rate=completion * ad * ae * beta,
                    per_cycle=[spend(1, ad), spend(1, ae), spend(1, beta), form(1, receptor)],
                    publish_extent=True)


alpha, beta, delta, ad, ae = (
    cell.stock(cytosol, name, U) for name in (
        "available_chrna1", "available_chrnb1", "available_chrnd", "chrna1_chrnd", "chrna1_chrne",
    )
)
route = EndplatePartners(alpha=alpha, beta=beta, delta=delta, epsilon=epsilon, ad=ad, ae=ae, receptor=closed)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, delta, ad, ae)}
