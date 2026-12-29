"""Conditional DMXL2 mRAVE contribution during gradient dissipation.

Compare existing pump ATP use as scaffold supply varies. Count the
supercomplex as one matched V1/V0 set and one DMXL2 trimer. Retain
the shared dissociation and ATP demand rules in l10_rave.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_rave import inactive, assembled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternateRave(Component):
    source = (
        "Q8TDJ6 PMID 40646309 human mRAVE, one DMXL2 and WDR7 "
        "joined by ROGDI. Extend lysosomal mechanism to the same "
        "endosomal sector cohort as DMXL1. Assume 1 T unit trimer "
        "assembly and split the 2 T DMXL1 unit association time "
        "between sector encounter and completion. Protect engaged "
        "trimer and assume no pumping before completion."
    )
    scaffold: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    catalyst: Stock = reads_amount(U)
    sectors: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    build = cycle(rate=assembly * scaffold * linker * partner,
                  per_cycle=[move(1, scaffold, catalyst), spend(1, linker), spend(1, partner)])
    capture = cycle(rate=binding * catalyst * sectors,
                    per_cycle=[move(1, sectors, occupied), spend(1, catalyst)])
    join = cycle(rate=turnover * occupied, per_cycle=[move(1, occupied, pump), form(1, catalyst)],
                 publish_extent=True)


scaffold, linker, partner, catalyst, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_dmxl2", "available_rogdi", "available_wdr7", "dmxl2_mrave", "dmxl2_mrave_v1_v0"))
parts: tuple[Component, ...] = (
    Access(pool=inactive).named("v1_v0_mrave_access"),
    Access(pool=catalyst).named("dmxl2_mrave_access"),
    # Owner policies for the linker and beta chain, which DMXL1 trimer
    # assembly and free ROGDI loss (l06_rogdi) also draw on.
    Access(pool=linker).named("available_rogdi_access"),
    Access(pool=partner).named("available_wdr7_access"),
    AlternateRave(scaffold=scaffold, linker=linker, partner=partner, catalyst=catalyst,
                  sectors=inactive, occupied=occupied, pump=assembled),
    synthesis(scaffold, 0 * U / T, source="Optional DMXL2 cohort, distinct from DMXL1."),
    degradation(catalyst, 0.25 / T, source="Borrow DMXL1 mRAVE free trimer lifetime of 4 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
