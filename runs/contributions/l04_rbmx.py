"""PMID 24692659: human hnRNP G binding supports SMN2 exon 7
inclusion. Represent joint Tra2-beta and RBMX commitment with
an alternative TRA2B:SRSF9 route. Count held in RNA and both factor totals. Restrict to a
supplied normal SMN2 cohort. Compare matched precursor with low and
high nuclear RBMX for Gemin8-dependent Sm capture. Both templates
compete for ribosomes. Keep skipped product separate without assigning
it assembly capacity in the pulse. Each full-length completion supplies
one potential SMN slot, abstracting oligomerization as in l01_smn.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_gemin2 as gem, l04_gemin8 as bridge, translation as tr
from runs.contributions.l04_srsf9 import free as srsf9
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmnSpliceChoice(Component):
    source = (
        "Assume 10% basal inclusion. At unit RBMX and TRA2B add "
        "0.5/T commitment, giving 40% total inclusion at fixed partners. "
        "Lump splicing and export into 1 T as for SRSF6."
    )
    pre: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    tra2b: Stock = reads_amount(U)
    # PMID 11875052, human SMN2 reporter. TRA2B mediates SRp30c
    # recruitment. Assume cooperative capture with no independent
    # SRSF9-RNA binding. Count the first commitment only, without
    # asserting physical exclusion of RBMX. Borrow RBMX timing.
    # Compare matched TRA2B with and without SRSF9 for full-length
    # completion and SRSF9 still available to MAPT.
    partner: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    binding = parameter(0.5 / (U * U * T), nonnegative=True)
    retain = flow(source=pre, target=included, rate=0.1 * completion * pre)
    skip = flow(source=pre, target=skipped, rate=0.9 * completion * pre)
    commit = cycle(rate=binding * pre * reader * tra2b,
                   per_cycle=[move(1, pre, held), spend(1, reader), spend(1, tra2b)])
    assist = cycle(rate=binding * pre * partner * tra2b,
                   per_cycle=[move(1, pre, alternative), spend(1, partner), spend(1, tra2b)])
    resolve = cycle(rate=completion * alternative,
                    per_cycle=[move(1, alternative, included), form(1, partner), form(1, tra2b)],
                    publish_extent=True)
    finish = cycle(rate=completion * held,
                   per_cycle=[move(1, held, included), form(1, reader), form(1, tra2b)],
                   publish_extent=True)


alternative = cell.stock(nucleus, "tra2b_srsf9_smn2", U)
tra2b = cell.stock(nucleus, "available_tra2b", U)
held = cell.stock(nucleus, "tra2b_rbmx_smn2", U)
pre = cell.stock(nucleus, "smn2_pre", U)
reader = cell.stock(nucleus, "available_rbmx", U)
included, skipped, busy, alternate, full, short = (
    cell.stock(cytosol, name, U) for name in
    ("smn2_full_rna", "smn2_skipped_rna", "smn2_full_ribosomes", "smn2_skipped_ribosomes",
     "new_full_smn", "new_skipped_smn")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("smn2_pre_access"),
    Access(pool=tra2b).named("tra2b_smn2_access"),
    SmnSpliceChoice(partner=srsf9, alternative=alternative, tra2b=tra2b, held=held, pre=pre, reader=reader, included=included, skipped=skipped),
    tr.Translation(message=included, free=tr.free, engaged=busy, product=full).named("smn2_full_translation"),
    tr.Translation(message=skipped, free=tr.free, engaged=alternate, product=short).named("smn2_skip_translation"),
    Access(pool=gem.gemin2).named("gemin2_access"),
    Access(pool=bridge.core).named("smn_gemin2_core_access"),
    gem.SmnCompetence(core=full, partner=gem.gemin2, ready=bridge.core).named("smn2_gemin2_binding"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alternative, held, pre, reader, included, skipped, busy, alternate, full, short)
}
start[tra2b] = 1 * U

