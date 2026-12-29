"""R-HSA-450494. Resolve a reversible HuR-bound FOS export cohort.

PMC139819 supports c-fos ARE binding and context-dependent protection.
Assume full-length human FOS has an exposed nuclear element, one
effective binding unit and persistent occupancy through export.
No oligomerization or phospho preference inferred. While HuR-bound,
assume the cytosolic RNA remains translatable and excludes BRF1.
Release returns the ordinary FOS substrate and supplies cytosolic
HuR for MYC binding or reimport. Count both complexes toward ELAVL1
and FOS totals. Import factors are buffered.

R-HSA-450387 and PMID 11018049 support HuR association with pp32
(ANP32A) and CRM1. Choose pp32 as the adaptor for this export cohort.
Assume SET and nucleoporins permissive and pp32 return rapid. Share
RanBP2-dependent stripping and CRM1 recycling with Chibby and PHAX.
Include arrived complexes in HuR, FOS, pp32, XPO1 and Ran balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_fos_cpsf3 as processing, l04_brf1_binding as fos
from runs.contributions import l06_elavl1 as myc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.contributions import l08_cby1 as pore
from runs.nuclear_inventory import cell, nucleus


class HuRShuttle(Component):
    source = (
        "Borrow MYC binding and dissociation at 1/T with unit partners. "
        "Assume 1 T for export like unoccupied FOS and 1 T reimport."
    )
    nuclear: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * nuclear * message,
                 per_cycle=[spend(1, nuclear), move(1, message, loaded)])
    detach = cycle(rate=off * loaded, per_cycle=[move(1, loaded, message), form(1, nuclear)])
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    export = cycle(
        rate=loading * loaded * adaptor * receptor * ran,
        per_cycle=[move(1, loaded, arrived), spend(1, adaptor), spend(1, receptor), spend(1, ran)],
        publish_extent=True,
    )
    strip = cycle(
        rate=pore.route.stripping * ranbp2 * arrived,
        per_cycle=[move(1, arrived, delivered), form(1, adaptor), form(1, stripped)],
    )
    release = cycle(rate=off * delivered,
                    per_cycle=[move(1, delivered, accessible), form(1, free)])
    recycle = flow(source=free, target=nuclear, rate=transit * free)


adaptor = cell.stock(nucleus, "available_anp32a", U)
arrived = cell.stock(cytosol, "xpo1_ran_anp32a_hur_fos", U)
nuclear = cell.stock(nucleus, "available_elavl1", U)
loaded = cell.stock(nucleus, "elavl1_fos", U)
delivered = cell.stock(cytosol, "elavl1_fos", U)
engaged = cell.stock(cytosol, "hur_fos_ribosomes", U)
parts: tuple[Component, ...] = (
    HuRShuttle(nuclear=nuclear, message=processing.ready, loaded=loaded,
               adaptor=adaptor, receptor=pore.xpo1, ran=pore.ran_gtp, arrived=arrived,
               ranbp2=pore.ranbp2, stripped=pore.stripped, delivered=delivered, accessible=fos.message, free=myc.hur),
    Access(pool=processing.ready).named("mature_fos_access"),
    Access(pool=loaded).named("nuclear_hur_fos_access"),
    Access(pool=myc.hur).named("cytoplasmic_hur_access"),
    tr.Translation(message=delivered, free=tr.free, engaged=engaged,
                   product=fos.protein).named("hur_fos_translation"),
)
start: dict[Stock, Quantity] = {adaptor: 1 * U, arrived: 0 * U, nuclear: 0 * U, loaded: 0 * U, delivered: 0 * U, engaged: 0 * U}
