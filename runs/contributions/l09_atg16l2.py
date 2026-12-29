"""R-HSA-9936620. PMID 22082872 mammalian cell experiments show
complex formation without rescue of canonical autophagosome formation.
Endogenous depletion showed no requirement. Restrict competition to
an optional coexpressing cohort and do not infer a basal phenotype.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_atg7 import conjugate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeAssembly(Component):
    source = (
        "Count one ATG16L2 equivalent per conjugate. Assume the ATG16L1 "
        "3/(U T) recruitment coefficient and a 2 T residence like "
        "l09_beclin retention. Hold total ATG16L2 fixed over a short "
        "pulse. Only released conjugate can join the canonical ligase."
    )
    partner: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(3 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * available * partner,
                     per_cycle=[spend(1, available), spend(1, partner), form(1, complexed)])
    release = cycle(rate=dissociation * complexed,
                    per_cycle=[spend(1, complexed), form(1, available), form(1, partner)])


partner = cell.stock(cytosol, "free_atg16l2", U)
complexed = cell.stock(cytosol, "atg12_atg5_atg16l2", U)
parts: tuple[Component, ...] = (
    AlternativeAssembly(partner=partner, available=conjugate, complexed=complexed),
    Access(pool=conjugate).named("atg12_atg5_access"),
)
start: dict[Stock, Quantity] = {partner: 0 * U, complexed: 0 * U}
