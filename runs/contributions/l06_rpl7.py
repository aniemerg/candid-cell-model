"""Vary nuclear RPL7 at fixed RPL8 with implicit RPL7 capture in
l05_rpl8 disabled. Count one RPL7 and one RNA through this branch
including descendants of the RIOX1 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l05_rpl8 as partner
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.contributions.l05_processome import remainder
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Rpl7Loading(Component):
    source = (
        "P18124, PMID 32669547 and human nuclear pre-60S PDB 8FL6 "
        "include RPL7 and RPL8. Assume one each and RPL7-first loading "
        "for this subset, without imposing that order on all particles. "
        "Use RPL8 1 T unit-input assembly scale. Free protein turnover "
        "does not use total hepatocyte half-life."
    )
    protein: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    # P50914 PMID 23636399 human structural protein. Yeast eL14
    # (PMC5961077) motivates early assembly. For this cohort assume
    # one eL14 after RPL7, before both RPL8 routes. Retain the protein
    # with rRNA. Timing and delivery match RPL7 scales, no conversion
    # from mature hepatocyte protein half-lives.
    waiting: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    el14: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    rpl8: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=loading * protein * rrna,
                    per_cycle=[move(1, rrna, waiting), spend(1, protein)])
    transit = parameter(1.5 / T, nonnegative=True)  # RPL27A lumped import
    deliver = cycle(rate=transit * el14, per_cycle=[move(1, el14, imported)])
    stabilize = cycle(rate=loading * waiting * imported,
                      per_cycle=[move(1, waiting, early), spend(1, imported)], publish_extent=True)
    assemble = cycle(rate=loading * early * rpl8,
                     per_cycle=[move(1, early, particle), spend(1, rpl8)], publish_extent=True)


protein = cell.stock(nucleus, "free_rpl7", U)
early = cell.stock(nucleus, "rpl7_pre60s_before_rpl8", U)
waiting = cell.stock(nucleus, "rpl7_pre60s_before_rpl14", U)
imported = cell.stock(nucleus, "imported_rpl14", U)
message = cell.stock(cytosol, "rpl14_message", U)
inactive = cell.stock(cytosol, "rpl14_short_tail", U)
engaged = cell.stock(cytosol, "rpl14_engaged", U)
el14 = cell.stock(cytosol, "free_rpl14", U)
assembly = Rpl7Loading(protein=protein, rrna=remainder, early=early,
                       waiting=waiting, imported=imported, el14=el14,
                       rpl8=partner.protein, particle=partner.plain)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=el14).named("translate_rpl14"),
    tr.MessageDecay(message=message, inactive=inactive).named("rpl14_decay"),
    Access(pool=el14).named("rpl14_access"),
    degradation(el14, 0.2 / T, source="Borrow unimported RPL27A loss."),
    assembly, Access(pool=protein).named("rpl7_access"),
    synthesis(protein, 0 * U / T, source="Optional nuclear delivery."),
    degradation(protein, 0.1 / T, source="Borrow RPL8 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {protein: 0 * U, early: 0 * U}
# One nuclear unit as for RPL21. Optional messages replenish this reserve.
start.update({imported: 1 * U, waiting: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, el14: 0 * U})


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl7 = measured_lifetime("RPL7", protein)
parts = life_rpl7.renew(parts)
start.update(life_rpl7.start)
