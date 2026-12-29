"""Multiciliated epithelial differentiation, PMID 24240477.
Vary parent-associated CEP63 sites at fixed deuterosome inputs.
Compare both completion extents and subsequent CPLANE positioning.
Free CEP152 plus both growing cohorts is constant. Each new centriole
consumes one material set and one opportunity at its respective site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ccdc78 import cep152, material, nascent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParentCentrioleGrowth(Component):
    source = (
        "PMID 24240477 vertebrate CEP63/DEUP1 pathways. Assume a finite "
        "pulse of CEP63-positive parent sites and permissive PLK4. Match "
        "CCDC78 branch 1 T recruitment and completion at unit stocks and "
        "immediate return of CEP152. Allocate two pool equivalents/T "
        "across both pathways. Site occupancy is an effective capacity."
    )
    site: Stock = reads_amount(U)
    recruiter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    building: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    recruitment_access = share(recruiter, capacity=limit * recruiter, grant=proportional)
    material_access = share(building, capacity=limit * building, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    growth = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * site * recruiter,
                    per_cycle=[move(1, site, occupied), spend(1, recruiter)])
    complete = cycle(rate=growth * occupied * building,
                     per_cycle=[move(1, building, product), spend(1, occupied), form(1, recruiter)],
                     publish_extent=True)


site = cell.stock(cytosol, "cep63_parent_growth_sites", U)
occupied = cell.stock(cytosol, "cep63_cep152_parent_sites", U)
parts: tuple[Component, ...] = (
    ParentCentrioleGrowth(site=site, recruiter=cep152, occupied=occupied, building=material, product=nascent),
)
start: dict[Stock, Quantity] = {site: 0 * U, occupied: 0 * U}
