"""Resolve the BYSL-retaining fraction of RIOK2 particles. Compare
cytosolic residence and available nuclear BYSL at matched uS10 supply.
Count each bound particle in the RIOK2 and small-subunit inventories.
Only the existing downstream machinery completes small-subunit release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l06_riok2 as rio
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class BystinTransit(Component):
    source = (
        "Q13895 PMIDs 17360433 and 17381424 mammalian 40S maturation. "
        "Assign one BYSL to a subset of late nuclear pre-40S particles. "
        "Capture represents retention through export, not necessarily "
        "first binding. Assume BYSL departs before final RIOK2 release "
        "with upstream remodeling implicit. Borrow 2/(U T) capture, "
        "2/T export and 1/T return from RIOK2. Assume 1 T release delay."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(2 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recycle = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * factor * precursor,
                    per_cycle=[move(1, precursor, held), spend(1, factor)])
    export = flow(source=held, target=exported, rate=transit * held)
    depart = cycle(rate=release * exported,
                   per_cycle=[move(1, exported, product), form(1, returning)], publish_extent=True)
    enter = flow(source=returning, target=factor, rate=recycle * returning)


free = cell.stock(nucleus, "available_bysl", U)
held = cell.stock(nucleus, "bysl_riok2_pre40s", U)
exported = cell.stock(cytosol, "bysl_riok2_pre40s", U)
returning = cell.stock(cytosol, "returning_bysl", U)
parts: tuple[Component, ...] = (
    BystinTransit(factor=free, precursor=rio.loaded, held=held, exported=exported,
                  returning=returning, product=rio.exported),
    Access(pool=free).named("bysl_access"),
    synthesis(free, 0 * U / T, source="Optional BYSL supply above the lumped route."),
    degradation(free, 0.05 / T, source="Borrow free RIOK2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, exported, returning)}


# BYSL (UniProt Q13895, GO:0005730) supplies the nucleus pool read by BystinTransit.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "BYSL", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
