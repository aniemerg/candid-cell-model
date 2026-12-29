"""O14548. PMID 30428348 human cell data support COX7A2L
dependence of III2-IV with little net bioenergetic effect. Model
one adapter per pair of III protomers plus one IV. Count only
this assembly, without assigning a requirement to respirasomes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_respiration as r
from runs.contributions.l10_complex_iv import active, oxygen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Supercomplex(Component):
    source = (
        "Assume rapid III pairing and adapter capture at 0.25/T "
        "for unit participants with 0.1/T dissociation, borrowing "
        "crista assembly scales. Protect IV while bound. Retain "
        "both III sites at 0.1/(U² T) each and IV at 0.25/(U² T) "
        "as in l10_respiration and l10_complex_iv. Use common "
        "cytochrome c with no privileged transfer."
    )
    adapter: Stock = reads_amount(U)
    iii: Stock = reads_amount(U)
    iv: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    association = parameter(0.25 / (U * U * U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    reduction = parameter(0.1 / (U * U * T), nonnegative=True)
    oxidation = parameter(0.25 / (U * U * T), nonnegative=True)
    join = cycle(rate=association * adapter * iii * iii * iv,
                 per_cycle=[spend(1, adapter), spend(2, iii), spend(1, iv), form(1, bound)],
                 publish_extent=True)
    leave = cycle(rate=release * bound,
                  per_cycle=[form(1, adapter), form(2, iii), form(1, iv), spend(1, bound)])
    pump = cycle(rate=2 * reduction * bound * qh2 * ferric,
                 per_cycle=[spend(1, qh2), spend(2, ferric), form(1, q), form(2, ferrous), form(4, drive)],
                 publish_extent=True)
    terminal = cycle(rate=oxidation * bound * ferrous * acceptor,
                     per_cycle=[spend(4, ferrous), spend(1, acceptor), form(4, ferric), form(4, drive)],
                     publish_extent=True)


adapter = cell.stock(matrix, "free_cox7a2l", U)
bound = cell.stock(matrix, "cox7a2l_iii2_iv", U)
parts: tuple[Component, ...] = (
    Supercomplex(adapter=adapter, iii=r.active_iii, iv=active, bound=bound, qh2=r.ubiquinol,
                 q=r.ubiquinone, ferric=r.oxidized_c, ferrous=r.reduced_c, acceptor=oxygen, drive=r.gradient),
    Access(pool=active).named("complex_iv_assembly_or_loss"),
    Access(pool=r.reduced_c).named("free_or_bound_oxidase_access"),
)
# Closed adapter pulse. Compare free IV loss and oxygen use at
# equal total IV. Count two III and one IV in each bound unit.
start: dict[Stock, Quantity] = {adapter: 0 * U, bound: 0 * U}
