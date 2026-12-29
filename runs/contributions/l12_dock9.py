"""Q9BZ29. PMID 19745154 resolves DOCK9-mediated GDP release
and discharge of activated CDC42. Follow individual DHR2 equivalents
without coupling protomers. No catalytic effect attributed to the
cadherin interaction screen. Assume membrane access to the shared
CDC42 cohort and forward exchange in a GTP-rich regime.

Compare free CDC42 for PIX and Arp2/3 recruitment with matched active
DOCK9 and different donor supplies. Bound contains one CDC42 and
one DOCK9 catalytic equivalent but no nucleotide. Each completion
uses one GTP following displacement of one GDP. Hydrolysis remains
with existing CDC42 routes, which buffer phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NucleotideExchange(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    # Assume two 0.5 T delays at unit inputs, comparable to FGD5
    # overall. Allow free enzyme turnover alongside capture.
    limit = parameter(3 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    capture = parameter(2 / (U * T), nonnegative=True)
    load = parameter(2 / (U * T), nonnegative=True)
    eject = cycle(rate=capture * enzyme * resting,
                  per_cycle=[move(1, resting, bound), spend(1, enzyme), form(1, released)])
    discharge = cycle(rate=load * bound * donor,
                      per_cycle=[move(1, bound, active), spend(1, donor), form(1, enzyme)],
                      publish_extent=True)


enzyme = cell.stock(cytosol, "membrane_active_dock9", U)
bound = cell.stock(cytosol, "dock9_nucleotide_free_cdc42", U)
parts: tuple[Component, ...] = (
    NucleotideExchange(enzyme=enzyme, resting=resting, bound=bound, donor=gtp, released=gdp, active=active),
    synthesis(enzyme, 0 * U / T, source="Optional endomembrane DOCK9 pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow FGD5 free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, bound: 0 * U}
