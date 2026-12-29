"""Optional GRK4-alpha pulse after DNAJC14 delivery. At fixed dopamine,
increased kinase draws on free DRD1 before Golf activation. Count surface,
bound, singly marked and internalized receptor once each. Only ligand-free
receptors enter this route. Track two transferred phosphates per completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dnajc14 import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConstitutiveD1Marking(Component):
    source = (
        "P32298 RHEA:12008. PMID 16338988 identifies agonist-independent "
        "Thr428 and Ser431 marking, increased internalization and reduced "
        "cAMP in an expression system. Assume both marks, unspecified order, "
        "commitment on first transfer and immediate uptake on second. "
        "Ignore recycling during pulse. Each step half the unit-stock "
        "dopamine association hazard. No native striatal abundance inferred."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * kinase * free * atp,
                  per_cycle=[move(1, free, single), move(1, atp, adp)], publish_extent=True)
    commit = cycle(rate=activity * kinase * single * atp,
                   per_cycle=[move(1, single, internal), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_grk4_alpha", U)
single = cell.stock(cytosol, "drd1_one_phosphate", U)
internal = cell.stock(cytosol, "internal_drd1_two_phosphates", U)
route = ConstitutiveD1Marking(kinase=active, free=surface, single=single, internal=internal,
                              atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, Access(pool=surface).named("drd1_surface_access"),
    synthesis(active, 0 * U / T, source="Only preloaded GRK4-alpha in this conditional pulse."),
    degradation(active, 0.1 / T, source="Borrow illustrative ADCY5 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, single: 0 * U, internal: 0 * U}
