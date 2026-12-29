"""O95967 with Q9UBX5. PMID 19570982: fibulin-5 binds tropoelastin
and can bind fibulin-4 at the same time. Fibulin-4 binds LOX
strongly, and LOX strengthens its contact with tropoelastin, giving
complexes proposed to direct cross-linking. N-terminal fibrillin-1
inhibits fibulin binding to LOX and tropoelastin. PMID 19855011:
fibulin-4 tethers LOX to tropoelastin. PMID 27339457 is not used.

Let matrix fibulin-4 join the existing fibulin-5:tropoelastin pair
of l06_fbln5 and dock extracellular LOX there. Docked LOX oxidizes
the tracked elastin lysine cohort and is retained. Fibulin-4 and
fibulin-5 bind directly here. LOX belongs only through fibulin-4,
and LOXL1 keeps its own fibulin-5 site in l02_loxl1. Either
fibulin can limit the tethered oxidase.

Deposition on LTBP4 proceeds from every state at the l06_fbln5
scale, so fibulin-4 does not slow it. Deposition returns fibulin-4
and LOX, following the fibrillin-1 displacement. Held fibulin-4 is
unavailable to restin, collagen IV and EMILIN1. Docked LOX is
unavailable to collagen and soluble elastin oxidation. Vary either
fibulin at fixed LOX, tropoelastin and calcium. Compare allysine,
links and deposited patches. Bridged holds one each of FBLN5, ELN
patch and EFEMP2. Tethered adds one LOX.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_elastin import aldehyde, lys
from runs.contributions.l02_ltbp4 import retained, scaffold, site
from runs.contributions.l02_restin import free
from runs.contributions.l05_cp import oxygen
from runs.contributions.l06_fbln5 import pair
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l09_bmp1 import oxidase
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pxdn import peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetheredOxidase(Component):
    source = (
        "PMIDs 19570982 and 19855011 give partners and direction. "
        "Surface plasmon resonance affinities there are not mapped "
        "to U. Assumed: 1:1:1:1 complex, fibulin-4 before LOX, "
        "1/(U T) capture and 0.5/T escape as for the fibulin-5 "
        "pair, LOX docking 1/(U T) and 1/T release with 0.25/(U^2 "
        "T) oxidation as at the LOXL1 site. RHEA:24544. Water "
        "buffered. One lysine, one O2, one ammonium and one "
        "peroxide per turnover."
    )
    pair: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    join = cycle(rate=capture * pair * bridge,
                 per_cycle=[move(1, pair, bridged), spend(1, bridge)])
    part = cycle(rate=off * bridged, per_cycle=[move(1, bridged, pair), form(1, bridge)])
    dock = cycle(rate=capture * bridged * enzyme,
                 per_cycle=[move(1, bridged, tethered), spend(1, enzyme)])
    undock = cycle(rate=release * tethered,
                   per_cycle=[move(1, tethered, bridged), form(1, enzyme)])
    oxidize = cycle(rate=activity * tethered * substrate * oxygen,
                    per_cycle=[move(1, substrate, aldehyde), spend(1, oxygen),
                               form(1, ammonia), form(1, peroxide)], publish_extent=True)
    settle = cycle(rate=capture * bridged * matrix,
                   per_cycle=[move(1, bridged, patch), move(1, matrix, retained),
                              form(1, bridge)], publish_extent=True)
    settle_tethered = cycle(rate=capture * tethered * matrix,
                            per_cycle=[move(1, tethered, patch), move(1, matrix, retained),
                                       form(1, bridge), form(1, enzyme)], publish_extent=True)


bridged = cell.stock(cytosol, "external_fbln5_tropoelastin_efemp2", U)
tethered = cell.stock(cytosol, "external_fbln5_tropoelastin_efemp2_lox", U)
parts: tuple[Component, ...] = (
    Access(pool=bridged).named("l01_fbln5_efemp2_bridged_access"),
    Access(pool=tethered).named("l01_fbln5_efemp2_tethered_access"),
    TetheredOxidase(pair=pair, bridge=free, bridged=bridged, enzyme=oxidase, tethered=tethered,
                    substrate=lys, aldehyde=aldehyde, oxygen=oxygen, ammonia=ammonium,
                    peroxide=peroxide, matrix=scaffold, retained=retained,
                    patch=site).named("l01_fbln5_efemp2_tethered_lox"),
)
start: dict[Stock, Quantity] = {bridged: 0 * U, tethered: 0 * U}
