"""Pre-import methylation partitions replicative H3 away from SETDB1.

Q03112 RHEA:60280. PMID 22939622 (mouse fibroblasts and biochemistry)
motivates a PRDM3-dependent cytosolic H3K9me1 route. PMC6379669 notes
weak activity and unresolved intrinsic catalysis. Count a competent
PR-domain-containing MECOM assembly, with any required partners implicit.
No activity assigned to short EVI1. Assume rapid SAM exchange.

Reallocate 1 U from nuclear K9-free positions to incoming cytosolic H3
within the same four-unit cohort. Compare equal import with and without
PRDM3 activity. Unmodified H3 enters the existing SETDB1/CAF1 substrate
pool. Methylated H3 bypasses that first transfer and deposits directly
into the shared me1 state read by GLP. Include both pre-import forms
in total K9. Each cytosolic me1 costs one SAM regardless of deposition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_kdm3a import me1
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb1 import soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IncomingH3(Component):
    source = (
        "PMID 22939622. Assume one tenth the SETDB1 effective transfer "
        "coefficient and 1 T transit for either form. Buffer chaperones "
        "and lump deposition with transport on the methylated branch."
    )
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    activity = parameter(0.03 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    write = cycle(rate=activity * enzyme * incoming * donor,
                  per_cycle=[move(1, incoming, marked), move(1, donor, spent)], publish_extent=True)
    enter = flow(source=incoming, target=nuclear, rate=transit * incoming)
    deposit = flow(source=marked, target=deposited, rate=transit * marked, publish_total=True)


enzyme = cell.stock(cytosol, "competent_prdm3", U)
incoming = cell.stock(cytosol, "soluble_replicative_h3k9_me0", U)
marked = cell.stock(cytosol, "soluble_replicative_h3k9_me1", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.05 * U / T, source="Assume steady assembly at 1 U."),
    degradation(enzyme, 0.05 / T, source="Borrow SETDB1 mean lifetime."),
    RemodelerAccess(pool=incoming).named("incoming_h3k9_access"),
    IncomingH3(enzyme=enzyme, incoming=incoming, marked=marked, donor=sam, spent=sah,
               nuclear=soluble, deposited=me1),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, incoming: 0 * U, marked: 0 * U}
