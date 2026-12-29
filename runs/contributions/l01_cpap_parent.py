"""CEP152 can recruit CPAP before completion of a parent wall.

PMID 21059844 supports CEP152-dependent centrosomal CPAP localization.
PMC3630357 supports CPAP association with the CEP135 cartwheel link.
Allow a conditional parent-directed assembly order alongside the
independent material-first route. Each loaded parent reserves one CPAP
wall set from the existing pool and one CEP63/CEP152 opportunity.
Completion incorporates the wall and SAS6/CEP135 set once, consuming
the parent opportunity and returning CEP152 as in ordinary growth.

At fixed wall supply compare deuterosome and parental completion with
different CEP152 abundance. Include committed wall sets downstream
in the marked tubulin balance. No additional actin or tubulin debit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep135 import spoke, wall
from runs.contributions.l01_cep152 import occupied, cep152, nascent
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParentWall(TransContact):
    source = (
        "Assume reversible reservation before final assembly, not a "
        "temporal claim about wall growth. Match CEP135 encounter "
        "1/(U T) and 2 T residence using matched-set units."
    )


class Completion(Component):
    source = "Assume unit assembly in 1 T as in the CEP152 material-first route."
    loaded: Stock = reads_amount(U)
    cartwheel: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    daughter: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=assembly * loaded * cartwheel,
                     per_cycle=[move(1, cartwheel, daughter), spend(1, loaded), form(1, released)],
                     publish_extent=True)


loaded = cell.stock(cytosol, "cep63_cep152_cpap_wall_parent", U)
parts: tuple[Component, ...] = (
    ParentWall(receptor=occupied, sites=wall, occupied=loaded),
    Completion(loaded=loaded, cartwheel=spoke, released=cep152, daughter=nascent)
    .named("cpap_parent_growth"),
    Access(pool=occupied).named("cep152_parent_growth_access"),
    Access(pool=loaded).named("cep152_parent_wall_access"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
