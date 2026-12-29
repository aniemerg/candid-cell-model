"""Protect assembled LAMP2A against the HSPA8 reset step.

R-HSA-9625197, PMID 20797626 (rat lysosome studies). Isolate the
post-transit window of the approximately 700 kDa translocation
complex. Assume the vacant multimer retains a GFAP contact until
HSPA8 engages. Per R-HSA-9626242, protected GFAP pairs in situ with
phospho-GFAP exposed by EEF1A1 departure. The pair must leave the
multimer before reset. Both contacts are on the cytosolic lysosome
surface. No claim about net CMA activation or GFAP filament dynamics.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_eef1a1 import vacant
from runs.contributions.l02_lamp2a import empty
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MultimerProtection(Component):
    source = (
        "Assume a conserved mobile GFAP pulse and one binding unit per "
        "multimer. Rapid reversible exchange, matching EEF1A1 rebinding "
        "with twice its docked residence. Permit two unit demands per T."
    )
    mobile: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    # Assume departure on the 0.5 T EEF1A1 departure scale.
    departure = parameter(2 / T, nonnegative=True)
    protected_access = share(protected, capacity=limit * protected, grant=proportional)
    pore_access = share(pore, capacity=limit * pore, grant=proportional)
    site_access = share(site, capacity=limit * site, grant=proportional)
    protect = cycle(rate=binding * mobile * pore,
                    per_cycle=[move(1, pore, protected), spend(1, mobile)])
    expose = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, pore), form(1, mobile)])
    pair = cycle(rate=binding * protected * site,
                 per_cycle=[move(1, site, ternary), spend(1, protected)])
    depart = cycle(rate=departure * ternary,
                   per_cycle=[move(1, ternary, paired), form(1, pore)], publish_extent=True)
    separate = cycle(rate=release * paired,
                     per_cycle=[move(1, paired, site), form(1, mobile)])


mobile = cell.stock(cytosol, "mobile_gfap", U)
protected = cell.stock(lysosome, "gfap_lamp2a_multimer", U)
paired = cell.stock(lysosome, "surface_phosphogfap_gfap", U)
ternary = cell.stock(lysosome, "phosphogfap_gfap_lamp2a_multimer", U)
route = MultimerProtection(mobile=mobile, pore=empty, protected=protected, site=vacant,
                           ternary=ternary, paired=paired)
parts: tuple[Component, ...] = (route,)
# At matched induced presentation compare LAMP2A reset with and without
# vacant phospho-GFAP at fixed mobile GFAP. Protected and ternary each
# hold two receptor units. Mobile + protected + ternary + paired is fixed.
# Paired and ternary also hold one phospho-GFAP site apiece.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, protected, paired, ternary)}
