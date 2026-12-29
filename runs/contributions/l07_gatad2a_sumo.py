"""R-HSA-9940470, PMID 16738318. SUMO1 on the NuRD bridge.

Human p66α reporter and interaction assays support SUMO1 sensitivity
and a K30 contribution to HDAC1 association. Resolve K30 only in an
HDAC1-compatible MBD3 context. K487 occupancy is unknown. One transfer
returns UBC9. Retain the tag through assembly over this short pulse.

Represent stronger association as 1.5-fold faster bridge formation,
a provisional effect size. Compare gain 1 and 1.5 at equal SUMO input
for PWWP2A access to core and CHD4-dependent closure. Preserve all
per-complex catalytic rates. Select CHD4 for the modified arm. Count one
SUMO and one GATAD2A across each tagged state. Only targeted complexes
occupy a remodeling site. Unmodified GATAD2A keeps its existing loss.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, parameter, spend
from runs import accessibility as ac
from runs.acetylation import Deacetylation
from runs.contributions import l07_nurd_bridge as b, l07_chd4_nurd as motor
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class GatadTransfer(DNMT1Conjugation):
    source = "PMID 16738318. Borrow SUMO1-loaded UBC9 1/(U T) transfer scale."


class TaggedBridge(b.NuRDBridge):
    source = "Assume enhanced encounter with the deacetylase core and unaltered release."
    gain = parameter(1.5, nonnegative=True)
    recruit = cycle(
        rate=gain * b.NuRDBridge.association * b.NuRDBridge.available
        * b.NuRDBridge.mbd * b.NuRDBridge.gatad,
        per_cycle=[spend(1, b.NuRDBridge.available), spend(1, b.NuRDBridge.mbd),
                   spend(1, b.NuRDBridge.gatad), form(1, b.NuRDBridge.bound)],
        publish_extent=True,
    )


tagged, bridged, assembled, localized = (cell.stock(nucleus, name, U) for name in (
    "gatad2a_k30_sumo1", "sumo1_mbd3_gatad2a_core", "sumo1_chd4_nurd", "localized_sumo1_chd4_nurd",
))
parts: tuple[Component, ...] = (
    GatadTransfer(loaded=charged, spent=free, reader=b.gatad2a, modified=tagged),
    TaggedBridge(available=b.core, mbd=b.mbd3, gatad=tagged, bound=bridged),
    motor.Chd4Assembly(available=bridged, mbd=motor.chd4, gatad=motor.partner,
                       bound=assembled).named("sumo_chd4_assembly"),
    motor.NuRDTargeting(reader=assembled, free=motor.sites, bound=localized).named("sumo_chd4_target"),
    motor.Chd4Closure(enzyme=localized, accessible=ac.opened, occluded=ac.closed, atp=motor.atp_c,
                      adp=motor.adp_c, pi=motor.phosphate_c).named("sumo_chd4_closure"),
    *(RemodelerAccess(pool=s).named("access_" + s.key.replace(".", "_")) for s in (bridged, assembled)),
    *(Deacetylation(catalyst=s, substrate=acetylated, recovered=unmarked).named(
        "erase_" + s.key.replace(".", "_")) for s in (bridged, assembled, localized)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, bridged, assembled, localized)}
