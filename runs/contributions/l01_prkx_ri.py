"""RI beta restraint of active PRKX in a conditional renal pulse.

PMID 20819953 supports inhibition of human PRKX by type I regulatory
subunits. Use mobile RI beta in addition to basal buffered regulation.
Compare polycystin-1 tail phosphorylation with fixed cAMP supply and
variable PRKACA competing for dimers. Count half and full once each
for RI beta and once and twice respectively for PRKX. Keep four
nucleotides with the saturated dimer until the existing release step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_prkx import active, camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prkar1b import dimer, saturated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrkxCapture(Component):
    source = (
        "Transfer l12_prkar1b sequential capture 1/(U T) per vacant "
        "site and concerted opening 1 T at unit cAMP. Assume matched "
        "catalytic partners, no mixed dimers. Bound kinase escapes "
        "free turnover. Allow incomplete complexes to dissociate at "
        "the basal PRKX reset scale 0.5/T."
    )
    free: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    open_dimer: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    opening = parameter(1 / (U * U * U * U * T), nonnegative=True)
    first = cycle(rate=2 * capture * free * kinase,
                  per_cycle=[move(1, free, one), spend(1, kinase)])
    undo = cycle(rate=escape * one, per_cycle=[move(1, one, free), form(1, kinase)])
    second = cycle(rate=capture * one * kinase, per_cycle=[move(1, one, two), spend(1, kinase)])
    release = cycle(rate=opening * two * signal * signal * signal * signal,
                    per_cycle=[move(1, two, open_dimer), form(2, kinase), spend(4, signal)],
                    publish_extent=True)


one = cell.stock(cytosol, "prkar1b_one_prkx", U)
two = cell.stock(cytosol, "prkar1b_two_prkx", U)
parts: tuple[Component, ...] = (
    PrkxCapture(free=dimer, kinase=active, one=one, two=two, signal=camp, open_dimer=saturated),
    Access(pool=dimer).named("prkar1b_free_access"),
    Access(pool=one).named("prkar1b_one_prkx_access"),
    Access(pool=active).named("prkx_active_access"),
)
start: dict[Stock, Quantity] = {one: 0 * U, two: 0 * U}
