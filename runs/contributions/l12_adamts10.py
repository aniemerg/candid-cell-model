"""PMID 21402694. Direct binding and enhanced fibrillin-1
deposition in cultured fibroblasts. Select the poorly processed
secreted ADAMTS10 cohort and resolve a nonproteolytic route.
Assume reversible capture of one mature chain before deposition.

Compare LTBP1 recruitment and alpha5 adhesion as ADAMTS10 varies
at matched FURIN output. A held complex contains one of each.
Deposition produces one chain with two different contact counts,
as in l05_fbn1, and returns the accessory protein.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_fbn1 import mature, sites, amino
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AssistedDeposition(Component):
    source = (
        "Assume matrix encounter 1/(U T) and 2 T dissociation "
        "time. Double the 0.5/T basal incorporation hazard on "
        "bound chains. No measured fold change transferred."
    )
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    deposit = cycle(rate=rate * held,
                    per_cycle=[move(1, held, exposed), form(1, amino), form(1, partner)], publish_extent=True)


free = cell.stock(cytosol, "external_proadamts10", U)
held = cell.stock(cytosol, "proadamts10_mature_fbn1", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("proadamts10_access"),
    Access(pool=held).named("proadamts10_fbn1_access"),
    synthesis(free, 0 * U / T, source="Optional fibroblast secretion."),
    degradation(free, 0.05 / T, source="Borrow EFEMP2 20 T free lifetime."),
    TransContact(receptor=free, sites=mature, occupied=held).named("adamts10_capture"),
    AssistedDeposition(held=held, partner=free, exposed=sites, amino=amino),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
