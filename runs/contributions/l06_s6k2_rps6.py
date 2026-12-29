"""Compare eIF4B reserve activation at equal S6K2 and increasing 40S.
Include bound and marked small subunits in the supply balance. The mark
persists into the pooled readiness cohort, tracked by transfer extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_processome as ss
from runs.contributions.l05_readiness import waiting
from runs.contributions.l06_s6k2 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmallSubunitS6(Component):
    source = (
        "OmniPath P01308-P62753 records insulin stimulation. Use active "
        "S6K2 as downstream kinase, PMID 10490847 mammalian S6K2 and "
        "S6 phosphorylation in S6K1-null ES cells. Resolve one representative "
        "phosphate on 40S-associated RPS6. Assume unit encounters and "
        "2/T access, no reversal in the short cohort. Same reservation "
        "rate after release, no inferred global translation gain."
    )
    enzyme: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    reserved: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    enzymes = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    particles = share(small, capacity=ceiling * small, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * enzyme * small, per_cycle=[spend(1, enzyme), move(1, small, bound)])
    transfer = cycle(rate=activity * bound * atp,
                     per_cycle=[move(1, bound, marked), move(1, atp, adp), form(1, enzyme)],
                     publish_extent=True)
    reserve = cycle(rate=ss.supply.pairing * marked * large,
                    per_cycle=[move(1, marked, reserved), spend(1, large)], publish_extent=True)


bound = cell.stock(cytosol, "s6k2_bound_40s", U)
marked = cell.stock(cytosol, "rps6_p_unpaired_40s", U)
parts: tuple[Component, ...] = (
    SmallSubunitS6(enzyme=active, small=ss.mature, bound=bound, marked=marked,
                    large=ss.spare, reserved=waiting, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U, marked: 0 * U}
