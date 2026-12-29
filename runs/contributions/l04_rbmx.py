"""PMID 24692659: human hnRNP G binding supports SMN2 exon 7
inclusion. Assume Tra2-beta and SRSF9 permissive. Restrict to a
supplied normal SMN2 cohort. Compare matched precursor with low and
high nuclear RBMX for Gemin8-dependent Sm capture. Both templates
compete for ribosomes. Keep skipped product separate without assigning
it assembly capacity in the pulse. Each full-length completion supplies
one potential SMN slot, abstracting oligomerization as in l01_smn.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_gemin2 as gem, l04_gemin8 as bridge, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmnSpliceChoice(Component):
    source = (
        "Rapid trace-RNA binding. Assume 10% basal inclusion and an "
        "additional 30 percentage points at saturation, midpoint 0.5 U. "
        "Lump splicing and export into 1 T as for SRSF6."
    )
    pre: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    _fraction = 0.1 + 0.3 * reader / (reader + 0.5 * U)
    retain = flow(source=pre, target=included, rate=completion * pre * _fraction)
    skip = flow(source=pre, target=skipped, rate=completion * pre * (1 - _fraction))


pre = cell.stock(nucleus, "smn2_pre", U)
reader = cell.stock(nucleus, "available_rbmx", U)
included, skipped, busy, alternate, full, short = (
    cell.stock(cytosol, name, U) for name in
    ("smn2_full_rna", "smn2_skipped_rna", "smn2_full_ribosomes", "smn2_skipped_ribosomes",
     "new_full_smn", "new_skipped_smn")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("smn2_pre_access"),
    SmnSpliceChoice(pre=pre, reader=reader, included=included, skipped=skipped),
    tr.Translation(message=included, free=tr.free, engaged=busy, product=full).named("smn2_full_translation"),
    tr.Translation(message=skipped, free=tr.free, engaged=alternate, product=short).named("smn2_skip_translation"),
    Access(pool=gem.gemin2).named("gemin2_access"),
    Access(pool=bridge.core).named("smn_gemin2_core_access"),
    gem.SmnCompetence(core=full, partner=gem.gemin2, ready=bridge.core).named("smn2_gemin2_binding"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pre, reader, included, skipped, busy, alternate, full, short)
}
