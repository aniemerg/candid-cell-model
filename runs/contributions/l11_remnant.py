"""In a recipient hepatocyte interpret the extracellular apoB48
pulse as post-lipolysis remnants. Omit AMN cargo and intestinal
production. Compare APOBR uptake and LDLR recycling across available
LDLRAP1. Each complex holds one LDLR and apoE-bearing particle,
only coated also holds one adaptor. Track imported ligand separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_apobr import outside
from runs.contributions.l08_ldlr import surface, internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_amn import arh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RemnantEntry(Component):
    source = (
        "R-HSA-174706 infers clathrin-mediated uptake from LDL "
        "endocytosis. PMID 8300609 apoE-dependent remnant capture. "
        "Select one exposed apoE determinant per incoming remnant, "
        "with HSPG presentation permissive. Interpret shared LDLRAP1 "
        "as a pit-associated site in this context. Assume one LDLR "
        "encounter per T at unit input and 2 T dwell, then AMN-like "
        "2/(U T) recruitment and 1/T uncoating plus acid release. "
        "End at endosomal delivery. Hepatocyte APOB 330000 copies/cell "
        "(PMID 35579278 row 3100) cannot set external remnant input."
    )
    remnant: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * remnant * receptor,
                 per_cycle=[move(1, remnant, complex_), spend(1, receptor)])
    detach = cycle(rate=escape * complex_, per_cycle=[move(1, complex_, remnant), form(1, receptor)])
    enter = cycle(rate=recruitment * adaptor * complex_,
                  per_cycle=[move(1, complex_, coated), spend(1, adaptor)], publish_extent=True)
    unload = cycle(rate=release * coated,
                   per_cycle=[move(1, coated, cargo), form(1, recycling), form(1, adaptor)],
                   publish_extent=True)


bound, coated, cargo = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_apoe_remnant_ldlr", "coated_apoe_remnant_ldlr_ldlrap1", "endosomal_apoe_remnant",
))
parts: tuple[Component, ...] = (
    RemnantEntry(remnant=outside, receptor=surface, complex_=bound, adaptor=arh,
                 coated=coated, recycling=internal, cargo=cargo),
    Access(pool=outside).named("apob48_remnant_access"),
    Access(pool=bound).named("remnant_ldlr_access"),
    Access(pool=arh).named("ldlrap1_pit_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
