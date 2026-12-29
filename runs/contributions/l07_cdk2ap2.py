"""A CDK2AP2-bearing CHD4 route shares the MBD3-GATAD2A bridge.

O75956. PMID 33283408 and PMC8246863 support peripheral NuRD
association. Represent one CDK2AP2-containing binding unit, leaving
oligomeric composition unresolved. Test substitution at the same
effective recruitment step as CDK2AP1. Neither physical exclusion
of CDK2AP1 nor a unique catalytic effect is inferred. Keep separate
from any cytoplasmic CDK2 interaction.

At fixed CHD4, bridge and limiting CDK2AP1 vary nuclear CDK2AP2.
Compare motor retention, competing core availability and Pol II access.
Each assembled or localized unit holds a bridge, a CHD4 and one
CDK2AP2 unit. Both retain existing dual-substrate deacetylation,
returning acetate. Each localized closure uses four ATP, yielding
four ADP and four Pi and shifting one accessible site to closed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_chd4_nurd as m
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


partner, assembled, localized = (
    cell.stock(nucleus, key, U) for key in
    ("available_cdk2ap2_units", "chd4_cdk2ap2_mbd3_gatad2a_nurd", "localized_chd4_cdk2ap2_nurd")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partner, assembled, localized)}
parts: tuple[Component, ...] = (
    pt.synthesis(partner, 0 * U / T, source="Optional nuclear CDK2AP2 supply."),
    pt.degradation(partner, 0.05 / T, source="Match free CDK2AP1 20 T lifetime."),
    m.Chd4Assembly(available=m.bridged["mbd3_a"], mbd=m.chd4, gatad=partner,
                   bound=assembled).named("cdk2ap2_motor_capture"),
    m.NuRDTargeting(reader=assembled, free=m.sites, bound=localized).named("cdk2ap2_motor_dock"),
    m.hydrolysis(assembled),
    m.hydrolysis(localized),
    m.Chd4Closure(enzyme=localized, accessible=ac.opened, occluded=ac.closed,
                  atp=m.atp_c, adp=m.adp_c, pi=m.phosphate_c).named("cdk2ap2_motor_closure"),
    *(RemodelerAccess(pool=s).named(f"cdk2ap2_access_{i}") for i, s in enumerate((partner, assembled))),
)
