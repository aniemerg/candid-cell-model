"""R-HSA-1592239. Human GABP regulation PMID 19951946.
PMC7186178 human TWNK supports a hexameric cohort and strand
opening. Count finite local exposure opportunities for SSBP1,
without specifying sequence, site length or genome replication.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_mterf1 import TerminationExpression
from runs.contributions.l03_ssbp1 import exposed
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class SiteExposure(Component):
    source = (
        "Lump one ring per six imported chains in one T. Assume "
        "one T per local opening at saturating ATP and unit ring, "
        "one U ATP midpoint, and one ATP bookkeeping minimum. "
        "Let uncoated sites reclose over one T."
    )
    single: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (6 * T), nonnegative=True)
    opening = parameter(1 / (U * T), nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=assembly * single,
                     per_cycle=[spend(6, single), form(1, ring)])
    expose = cycle(rate=opening * ring * closed * atp / (1 * U + atp),
                   per_cycle=[move(1, closed, exposed), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    reclose = cycle(rate=closing * exposed, per_cycle=[move(1, exposed, closed)])


locus = cell.stock(nucleus, "twnk_promoter", U)
bound = cell.stock(nucleus, "twnk_gabp", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "twnk_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
single = cell.stock(matrix, "free_twnk", U)
ring = cell.stock(matrix, "twnk_hexamer", U)
closed = cell.stock(matrix, "closed_mtssb_sites", U)
# Borrow MTERF1 promoter and import kinetics. Closed + exposed +
# SSBP1-covered opportunities are conserved at any GABP supply.
parts: tuple[Component, ...] = (
    TerminationExpression(factor=dimer, locus=locus, bound=bound, message=message,
                          precursor=precursor, active=single).named("twnk_expression"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_twnk"),
    tr.MessageDecay(message=message, inactive=inactive).named("twnk_decay"),
    SiteExposure(single=single, ring=ring, closed=closed, exposed=exposed,
                 atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=exposed).named("mtssb_exposed_access"),
    degradation(ring, 0.05 / T, source="Borrow POLRMT 20 T lifetime for intact rings."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, single, ring, closed)
}
