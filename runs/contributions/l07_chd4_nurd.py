"""R-HSA-9940468. GATAD2A recruits CHD4 and CDK2AP1 to a shared bridge.

PMC8246863, human NuRD crosslinking and binding studies support both
partners at GATAD2A CR2. Choose MBD3 and one CHD4 plus one CDK2AP1
binding unit of unresolved oligomerization. Resolve the joint route
only. No assertion that CDK2AP1 is required in all motor complexes.
PMID 33283408 motivates the single motor per bridge approximation.

The GATAD2A input retains its existing supply and loss. Primary human
hepatocyte estimates of 23700 copies/cell (PMID 35579278, EV2 Tab3)
and 17.371–17.651 h half-life (PMID 29449567, Data 2) describe total
protein. Nuclear free fraction, U per copy and hours per T are unknown.

At fixed MBD3-GATAD2A compare CDK2AP1 pulses. Recruitment takes CHD4
from ChAHP and the bridge from CHD3. Both assembled states retain
one core's K27 activity. Only docked motor spends ATP to reduce access
to Pol II. Include both states in bridge, CHD4 and CDK2AP1 balances.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.acetylation import Deacetylation
from runs.contributions.l07_chahp2 import chd4
from runs.contributions.l07_chd3 import atp_c, adp_c, phosphate_c
from runs.contributions.l07_mbd3 import NuRDTargeting, TargetedClosure, sites
from runs.contributions.l07_nurd_bridge import NuRDBridge, bridged
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class Chd4Assembly(NuRDBridge):
    source = "Borrow bridge ternary recruitment at 1/(U² T) and 2 T residence. No binding order inferred."


class Chd4Closure(TargetedClosure):
    source = "Assume shared 0.4/(U² T) MBD3 closure scale and one ATP per effective transition."


partner = cell.stock(nucleus, "available_cdk2ap1_units", U)
assembled = cell.stock(nucleus, "chd4_cdk2ap1_mbd3_gatad2a_nurd", U)
localized = cell.stock(nucleus, "localized_chd4_cdk2ap1_nurd", U)
parts: tuple[Component, ...] = (
    synthesis(partner, 0 * U / T, source="Optional available CDK2AP1 supply."),
    degradation(partner, 0.05 / T, source="Borrow free CHD4 20 T lifetime."),
    RemodelerAccess(pool=partner).named("cdk2ap1_access"),
    Chd4Assembly(available=bridged["mbd3_a"], mbd=chd4, gatad=partner, bound=assembled),
    RemodelerAccess(pool=assembled).named("chd4_nurd_access"),
    NuRDTargeting(reader=assembled, free=sites, bound=localized).named("chd4_nurd_target"),
    Chd4Closure(enzyme=localized, accessible=ac.opened, occluded=ac.closed,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(Deacetylation(catalyst=s, substrate=acetylated, recovered=unmarked).named(
        "erase_" + s.key.replace(".", "_")) for s in (assembled, localized)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partner, assembled, localized)}
