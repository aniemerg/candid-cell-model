"""PMID 15546872 supports MBNL2 promotion of INSR exon 11 inclusion.
Use direction only for an optional adipocyte-like input. Pool MBNL1
and other factors into background splicing. Assume extra inclusion
competes kinetically with skipping, changing early ribosome occupancy.
Keep both isoforms eligible for the pooled insulin response. No
isoform-specific ligand affinities or signaling strengths inferred.

PMID 15075343 supports proreceptor dimerization before maturation.
Count two chains per new receptor through capture and uptake. Compare
early proreceptor and surface delivery at fixed RNA with and without
accessible nuclear MBNL2. Keep templates stable over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l06_insr as receptor, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ReceptorChoice(Component):
    source = (
        "Assume equal baseline hazards with 1 T mean splicing and "
        "export. At unit MBNL2 double the inclusion hazard."
    )
    pre: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    basal = parameter(0.5 / T, nonnegative=True)
    extra = parameter(0.5 / (U * T), nonnegative=True)
    skip = flow(source=pre, target=short, rate=basal * pre)
    include = flow(source=pre, target=long, rate=(basal + extra * factor) * pre)


class ReceptorMaturation(Component):
    source = (
        "Pool secretory processing and surface arrival after dimerization. "
        "Assume 1 T chain consumption at unit chain and 1 T transit."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=pairing * chain * chain,
                 per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)
    deliver = flow(source=dimer, target=mature, rate=transit * dimer)


factor = cell.stock(nucleus, "available_mbnl2", U)
pre = cell.stock(nucleus, "insr_pre", U)
short, long, busy_a, busy_b, chain, dimer = (
    cell.stock(cytosol, name, U) for name in
    ("insr_a_mrna", "insr_b_mrna", "insr_a_ribosomes", "insr_b_ribosomes", "proinsr_chain", "proinsr_dimer")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("insr_pre_access"),
    ReceptorChoice(pre=pre, factor=factor, short=short, long=long),
    tr.Translation(message=short, free=tr.free, engaged=busy_a, product=chain).named("insr_a_translation"),
    tr.Translation(message=long, free=tr.free, engaged=busy_b, product=chain).named("insr_b_translation"),
    ReceptorMaturation(chain=chain, dimer=dimer, mature=receptor.receptor),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, pre, short, long, busy_a, busy_b, chain, dimer)
}
