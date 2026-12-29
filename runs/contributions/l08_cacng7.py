"""P62955. PMID 21127204 Fig 3 and discussion, HEK expression
of alpha1C/beta1b without alpha2delta1. Gamma7 shifts activation
left, with reported peak current density at +10 mV of 5.3 versus
2 pA/pF. No inference of the native cardiac composition.

Compare the same opening drive with and without gamma7 at limited
alpha2delta1. Follow shared conducting channels and calcium removal.
Count one gamma7, beta1b and pore per assembled and delivered
channel plus cumulative openings. Stable cohort for one pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l03_cacng4 import folded, conducting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaSeven(Component):
    source = (
        "Assume gamma7 joins after folding. Borrow ordinary completion "
        "1/(U T) and transit 0.8/T. Use a provisional 5.3/2 gain on "
        "initial recruitment under a short +10 mV drive, absorbing "
        "expression and gating into one effective rate. No voltage "
        "curve or single-channel conductance inferred. Drive off at rest."
    )
    precursor: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    opening = parameter(0 / T, nonnegative=True)
    gain = parameter(2.65, nonnegative=True)
    recruit = cycle(rate=association * precursor * gamma,
                    per_cycle=[move(1, precursor, assembled), spend(1, gamma)])
    deliver = flow(source=assembled, target=ready, rate=transit * assembled)
    activate = flow(source=ready, target=opened, rate=gain * opening * ready, publish_total=True)


gamma, assembled, closed = (cell.stock(cytosol, name, U) for name in (
    "available_cacng7", "cav12_beta1b_gamma7", "surface_cav12_beta1b_gamma7",
))
parts: tuple[Component, ...] = (
    GammaSeven(precursor=folded, gamma=gamma, assembled=assembled, ready=closed, opened=conducting),
    Access(pool=folded).named("cav12_beta1b_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gamma, assembled, closed)}
