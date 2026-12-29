"""O94989. PMID 12775584 and PMC2967209 support RhoA exchange
by Ephexin5. Restrict to a developmental neuronal pulse before
EphB-dependent turnover. Exclude Ephexin5 from the generic GEF
input and leave active RhoA hydrolysis to existing GAP routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import membrane, signal, gdp, gtp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EphexinExchange(Component):
    source = (
        "Pool encounter and GDP release, retaining one exchange "
        "factor per empty RhoA. Assume 1 T capture at unit partner "
        "as in l02_arhgap18, 0.5 T loading at 1 U nucleotide and "
        "equal GDP and GTP association constants. No GTP cleavage."
    )
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    open_site = cycle(rate=capture * enzyme * resting,
                      per_cycle=[move(1, resting, empty), spend(1, enzyme), form(1, released)])
    reload = cycle(rate=loading * empty * released,
                   per_cycle=[move(1, empty, resting), spend(1, released), form(1, enzyme)])
    activate = cycle(rate=loading * empty * donor,
                     per_cycle=[move(1, empty, active), spend(1, donor), form(1, enzyme)],
                     publish_extent=True)


free = cell.stock(cytosol, "available_arhgef15", U)
empty = cell.stock(cytosol, "arhgef15_empty_rhoa", U)
parts: tuple[Component, ...] = (
    EphexinExchange(enzyme=free, resting=membrane, empty=empty, active=signal, donor=gtp, released=gdp),
    Access(pool=empty).named("ephexin5_loading_access"),
    Access(pool=free).named("ephexin5_access"),
    synthesis(free, 0 * U / T, source="Optional active neuronal Ephexin5 supply."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime before EphB activation."),
)
# Compare ROCK2 drive across GDP inputs. Include empty in both RhoA
# and GEF totals but exclude it from the guanine nucleotide balance.
start: dict[Stock, Quantity] = {free: 0 * U, empty: 0 * U}
