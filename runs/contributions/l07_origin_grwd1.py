"""A finite nuclear GRWD1 pool shared by G1 origins and pre-60S.

Q9BQ67, PMID 25990725. In human cells GRWD1 recruitment at two
origins depended on CDC6 and CDT1, with decreased MCM loading upon
GRWD1 depletion. Use a transient GRWD1-associated accessible state
at eligible occupied origins, retaining implicit permissive CDT1 as
in ORC4. Treat CDC6 as rapidly exchanging for both routes. Extrapolating
to the modeled cohort and a twofold loading advantage are assumptions.
The hepatocyte total of ~34200 copies (PMID 35579278 EV2) does not
resolve G1 nuclear availability, ploidy or copies/U. Keep the existing
optional GRWD1 supply and loss.

With CDC6, ORC4 and unloaded MCM available, compare a fixed GRWD1 pulse
with and without competing imported RPL3. Count each engaged slot once
in origin, ATP-bound ORC and GRWD1 totals. Each route retires one slot,
delivers two hexamers to CMG assembly and hydrolyzes one extra ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_orc4 as o, l06_grwd1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class AccessibleOrigin(Component):
    source = "PMID 25990725. Assume unit encounter at 1 U inputs, 2 T residence and twice ORC4 loading."
    site: Stock = reads_amount(U)
    grwd: Stock = reads_amount(U)
    cdc: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    orc: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * site * grwd * cdc,
                 per_cycle=[spend(1, site), spend(1, grwd), form(1, held)])
    leave = cycle(rate=release * held,
                  per_cycle=[spend(1, held), form(1, grwd), form(1, site)])
    license = cycle(
        rate=2 * o.loading.loading * held * cdc * free * free * atp,
        per_cycle=[spend(1, held), spend(2, free), spend(1, atp), form(1, grwd),
                   form(1, orc), form(1, licensed), form(2, loaded), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


held = cell.stock(nucleus, "grwd1_orc_origin", U)
start: dict[Stock, Quantity] = {held: 0 * U}
parts: tuple[Component, ...] = (
    AccessibleOrigin(site=o.occupied, grwd=l06_grwd1.free, cdc=o.cdc6, held=held,
                     orc=o.assembled, licensed=o.licensed, free=o.mcm, loaded=o.l10_cmg.mcm,
                     atp=o.atp_c, adp=o.adp_c, pi=o.phosphate_c),
    RemodelerAccess(pool=held).named("grwd1_origin_exchange"),
    RemodelerAccess(pool=o.mcm).named("unloaded_mcm_exchange"),
)
