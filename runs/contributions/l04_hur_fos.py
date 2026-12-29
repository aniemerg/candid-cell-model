"""R-HSA-450494. Resolve a reversible HuR-bound FOS export cohort.

PMC139819 supports c-fos ARE binding and context-dependent protection.
Assume full-length human FOS has an exposed nuclear element, one
effective binding unit and persistent occupancy through export.
No oligomerization or phospho preference inferred. While HuR-bound,
assume the cytosolic RNA remains translatable and excludes BRF1.
Release returns the ordinary FOS substrate and supplies cytosolic
HuR for MYC binding or reimport. Count both complexes toward ELAVL1
and FOS totals. Import factors and export carriers are buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_fos_cpsf3 as processing, l04_brf1_binding as fos
from runs.contributions import l06_elavl1 as myc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HuRShuttle(Component):
    source = (
        "Borrow MYC binding and dissociation at 1/T with unit partners. "
        "Assume 1 T for export like unoccupied FOS and 1 T reimport."
    )
    nuclear: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * nuclear * message,
                 per_cycle=[spend(1, nuclear), move(1, message, loaded)])
    detach = cycle(rate=off * loaded, per_cycle=[move(1, loaded, message), form(1, nuclear)])
    export = flow(source=loaded, target=delivered, rate=transit * loaded, publish_total=True)
    release = cycle(rate=off * delivered,
                    per_cycle=[move(1, delivered, accessible), form(1, free)])
    recycle = flow(source=free, target=nuclear, rate=transit * free)


nuclear = cell.stock(nucleus, "available_elavl1", U)
loaded = cell.stock(nucleus, "elavl1_fos", U)
delivered = cell.stock(cytosol, "elavl1_fos", U)
engaged = cell.stock(cytosol, "hur_fos_ribosomes", U)
parts: tuple[Component, ...] = (
    HuRShuttle(nuclear=nuclear, message=processing.ready, loaded=loaded,
               delivered=delivered, accessible=fos.message, free=myc.hur),
    Access(pool=processing.ready).named("mature_fos_access"),
    Access(pool=loaded).named("nuclear_hur_fos_access"),
    Access(pool=myc.hur).named("cytoplasmic_hur_access"),
    tr.Translation(message=delivered, free=tr.free, engaged=engaged,
                   product=fos.protein).named("hur_fos_translation"),
)
start: dict[Stock, Quantity] = {nuclear: 0 * U, loaded: 0 * U, delivered: 0 * U, engaged: 0 * U}
