"""Vary nuclear RPL7 at fixed RPL8 with implicit RPL7 capture in
l05_rpl8 disabled. Count one RPL7 and one RNA through this branch
including descendants of the RIOX1 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l05_rpl8 as partner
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
    early: Stock = reads_amount(U)
    rpl8: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=loading * protein * rrna,
                    per_cycle=[move(1, rrna, early), spend(1, protein)])
    assemble = cycle(rate=loading * early * rpl8,
                     per_cycle=[move(1, early, particle), spend(1, rpl8)], publish_extent=True)


protein = cell.stock(nucleus, "free_rpl7", U)
early = cell.stock(nucleus, "rpl7_pre60s_before_rpl8", U)
assembly = Rpl7Loading(protein=protein, rrna=remainder, early=early,
                       rpl8=partner.protein, particle=partner.plain)
parts: tuple[Component, ...] = (
    assembly, Access(pool=protein).named("rpl7_access"),
    synthesis(protein, 0 * U / T, source="Optional nuclear delivery."),
    degradation(protein, 0.1 / T, source="Borrow RPL8 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {protein: 0 * U, early: 0 * U}
