"""P21359 PMID 22751498. SPRED1 recruits neurofibromin to the
plasma membrane. Model a conditional finite adaptor cohort with one
GAP equivalent per occupied site. Assume recruitment excludes
SPRED2, and both can reach unoccupied NRAS-GTP. Borrow SPRED2
association and hydrolysis 1/(U T) and 2 T residence. Bound GAP is
protected until release. Compare SHOC2 loading with SPRED2-dependent
RRAS2 reset. Each NRAS reset retains GDP and releases one phosphate."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l01_spred2 import nf1, nras, gdp, phosphate_c


class SpredOneRecruitment(Component):
    source = __doc__
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    # l09_nf1_spred lets the KBTBD7 ligase draw on SPRED1-held NF1 beside release.
    # Assume the 2/T proportional ceiling used for SPRED2-held NF1 in l01_spred2.
    ceiling = parameter(2 / T, nonnegative=True)
    held_access = share(held, capacity=ceiling * held, grant=proportional)
    tether = cycle(rate=capture * adaptor * mobile,
                   per_cycle=[move(1, mobile, held), spend(1, adaptor)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, mobile), form(1, adaptor)])
    reset = cycle(rate=turnover * held * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


adaptor = cell.stock(cytosol, "membrane_spred1", U)
held = cell.stock(cytosol, "spred1_neurofibromin", U)
reaction = SpredOneRecruitment(
    adaptor=adaptor,
    held=held,
    mobile=nf1,
    loaded=nras,
    spent=gdp,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    adaptor: 0 * U,
    held: 0 * U,
}
