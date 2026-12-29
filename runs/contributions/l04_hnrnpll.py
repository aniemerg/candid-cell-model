"""PMID 18669861 and PMC3384337. Human lymphocyte RNA data
support basal hnRNP L repression of CD45 exon 4, stronger LL repression
of exon 4 and LL-dependent exon 6 repression. Model just exon 4 on
a supplied PTPRC pulse. Exons 5 and 6 unspecified, so neither product
is taken to specify a complete receptor isoform or cell behavior.

Assume effectively competing commitments by either paralog, without
an obligatory protein dimer. Compare LL pulses for free L available
to its poison exon and for exon 4 outcomes. Count one L or LL per
corresponding retained precursor and one RNA through resolution
and export. Templates remain stable over this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hnrnpl as auto, l04_adar2 as export
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ExonFour(Component):
    source = "Borrow L 1 T unit capture and resolution. Assume twice the capture rate for LL."
    precursor: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    extra: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    resolution = parameter(1 / T, nonnegative=True)
    include = flow(source=precursor, target=included, rate=resolution * precursor)
    bind_l = cycle(rate=capture * first * precursor,
                   per_cycle=[move(1, precursor, basal), spend(1, first)])
    bind_ll = cycle(rate=2 * capture * second * precursor,
                    per_cycle=[move(1, precursor, extra), spend(1, second)])
    skip_l = cycle(rate=resolution * basal, per_cycle=[move(1, basal, skipped), form(1, first)])
    skip_ll = cycle(rate=resolution * extra, per_cycle=[move(1, extra, skipped), form(1, second)])


ll, precursor, basal, extra, included, skipped, cargo_a, cargo_b = (
    cell.stock(nucleus, key, U) for key in (
        "available_hnrnpll", "ptprc_pre", "ptprc_hnrnpl", "ptprc_hnrnpll", "ptprc_ex4", "ptprc_skip4",
        "tap_ptprc_ex4", "tap_ptprc_skip4",
    )
)
first = cell.stock(cytosol, "ptprc_ex4_message", U)
second = cell.stock(cytosol, "ptprc_skip4_message", U)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("ptprc_access"),
    ExonFour(precursor=precursor, first=auto.free, second=ll, basal=basal, extra=extra,
             included=included, skipped=skipped),
    export.HostDelivery(nuclear=included, receptor=export.tap.pair, loaded=cargo_a,
                        message=first).named("ptprc_ex4_export"),
    export.HostDelivery(nuclear=skipped, receptor=export.tap.pair, loaded=cargo_b,
                        message=second).named("ptprc_skip4_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    ll, precursor, basal, extra, included, skipped, cargo_a, cargo_b, first, second,
)}
