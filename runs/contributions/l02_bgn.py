"""R-HSA-2466106. PMID 11259413 localizes biglycan near the
N-terminal triple-helix boundary of collagen VI. Select this contact
only. Track a representative accessible contact per tetramer with
mature extracellular biglycan. Do not convert hepatocyte copy counts
to extracellular concentration or assume specific GAG composition.

Use l02_col6_turnover free-tetramer allocation. Test temporary
retention outside the gelatinase-accessible pool, without inferring
direct protease inhibition. Assume XIV encounter and residence scales
of 1/(U T) and 4 T. Count four of each VI chain per complex and
one biglycan core. Ignore larger networks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col6 import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProteoglycanRetention(Component):
    source = __doc__
    core: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * core * partner,
                 per_cycle=[move(1, core, bound), spend(1, partner)], publish_extent=True)
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, core), form(1, partner)], publish_extent=True)


bgn = cell.stock(cytosol, "matrix_biglycan", U)
bound = cell.stock(cytosol, "matrix_biglycan_collagen_vi", U)
route = ProteoglycanRetention(core=bgn, partner=secreted, bound=bound).named("biglycan_vi")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bgn: 0 * U, bound: 0 * U}
