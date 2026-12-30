"""Two assembled cyclin D-CDK6 variants compete for priming and free RB1.

Complex Portal CPX-2014 and CPX-2013, PMID 8114739. Count one CDK6
and one D1 or D3 per pair. The binding modules supply unprimed pairs
and recover both partners on dissociation. Reserve a pair only upon
activation and preserve its cyclin identity. No free chain or CDK4
cohort enters these catalytic terms.

UniProt Q00534 and the complex descriptions motivate one activation
loop phosphate per competent pair. Transfer the CAK dependence of
the related CDK4 route in l02_cdk4_release (PMID 23622515). Assume
one CDK7-cyclin H-MAT1 capacity shared by the two D variants under
rapid occupancy. The CAK is the existing free nuclear cohort. Do
not infer a measured CDK6 activation rate from CDK4. Hold the active
pair intact over the short interval. Unprimed dissociation competes
with priming. Active-pair dephosphorylation and retirement are
unresolved, so persistent accumulation is outside this approximation.

RHEA:17989 gives protein serine transfer. Restrict available RB1 to
a cohort with one accessible matching serine. This reaction marks
only free RB1. It cannot directly release a bound factor or establish
a later cell-cycle transition. Use existing CTDSPL for return as in
l06_ctdspl, conditional on a compatible site (PMID 15051889). Keep
this cohort separate from RB1 marked in other complexes. The reset
is a dilute phosphatase approximation and releases one phosphate.
Activation consumes one ATP per primed complex. Each subsequent RB1
mark consumes another ATP. Retain the first phosphate on CDK6.

Assume rapid nucleocytosolic nucleotide exchange. Use 1 U and 1/T
reference scales from unit-input G1 kinase comparisons. The two
activation midpoints, substrate midpoint and turnover fractions
are illustrative. Buffer Mg, water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.bl_cpx_2013 import pair as d3_pair
from runs.contributions.bl_cpx_2014 import pair as d1_pair
from runs.contributions.l02_cdk4_release import cak
from runs.contributions.l06_ctdspl import RbReturn, active as phosphatase
from runs.contributions.l07_e2f import rb1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class CDK6Activation(Component):
    source = (
        "CPX-2014 and CPX-2013. Borrow CAK priming from CDK4, "
        "PMID 23622515. Preserve the two kinds of activated assemblies."
    )
    cak: Stock = reads_amount(U)
    unprimed_d1: Stock = reads_amount(U)
    unprimed_d3: Stock = reads_amount(U)
    active_d1: Stock = reads_amount(U)
    active_d3: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    d1_half = parameter(1 * U, within=(0.001, 1000))
    d3_half = parameter(1 * U, within=(0.001, 1000))
    atp_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _d1 = unprimed_d1 / d1_half
    _d3 = unprimed_d3 / d3_half
    _available = turnover * cak * atp / (atp_half + atp) / (1 + _d1 + _d3)
    prime_d1 = cycle(
        rate=_available * _d1,
        per_cycle=[move(1, unprimed_d1, active_d1), move(1, atp, adp)],
        publish_extent=True,
    )
    prime_d3 = cycle(
        rate=_available * _d3,
        per_cycle=[move(1, unprimed_d3, active_d3), move(1, atp, adp)],
        publish_extent=True,
    )


class CDK6Transfer(Component):
    source = (
        "Q00534, RHEA:17989, PMID 8114739 and CPX-2013/2014. "
        "Assume independent turnover estimates at fixed Mg."
    )
    active_d1: Stock = reads_amount(U)
    active_d3: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rb_half = parameter(1 * U, within=(0.001, 1000))
    atp_half = parameter(1 * U, within=(0.001, 1000))
    turnover_d1 = parameter(1 / T, nonnegative=True)
    turnover_d3 = parameter(1 / T, nonnegative=True)
    _occupancy = substrate / (rb_half + substrate) * atp / (atp_half + atp)
    mark_d1 = cycle(
        rate=turnover_d1 * active_d1 * _occupancy,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )
    mark_d3 = cycle(
        rate=turnover_d3 * active_d3 * _occupancy,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


class CDK6TargetReset(RbReturn):
    source = (
        "PMID 15051889. Assume the free marked RB1 cohort has one "
        "CTDSPL-accessible phosphate. Borrow the dilute reset rate "
        "of 1/(U T) from the corresponding CDK4 comparison."
    )


active_d1 = cell.stock(nucleus, "primed_cyclin_d1_cdk6", U)
active_d3 = cell.stock(nucleus, "primed_cyclin_d3_cdk6", U)
marked = cell.stock(nucleus, "cdk6_monophosphorylated_rb1", U)
parts: tuple[Component, ...] = (
    Access(pool=d1_pair).named("assembly_flux_d1_cdk6_access"),
    Access(pool=d3_pair).named("assembly_flux_d3_cdk6_access"),
    CDK6Activation(
        cak=cak, unprimed_d1=d1_pair, unprimed_d3=d3_pair,
        active_d1=active_d1, active_d3=active_d3, atp=atp_c, adp=adp_c,
    ).named("assembly_flux_cdk6_priming"),
    CDK6Transfer(
        active_d1=active_d1, active_d3=active_d3,
        substrate=rb1, product=marked, atp=atp_c, adp=adp_c,
    ).named("assembly_flux_cdk6_rb1"),
    CDK6TargetReset(
        enzyme=phosphatase, substrate=marked, available=rb1, pi=phosphate_c,
    ).named("assembly_flux_cdk6_target_reset"),
)
start: dict[Stock, Quantity] = {active_d1: 0 * U, active_d3: 0 * U, marked: 0 * U}
