"""Resolve a CFIm-enhanced step between exon joining and TREX-2 loading.

R03 Q16630 GO:0031124, GO:0046833 and mRNA binding IDA 449593.
Human processing assays (PMID 29276085) support enhanced recruitment
through CPSF6-containing CFIm. Purified human machinery (PMC8887125)
supports basal cleavage without CFIm. Keep the CPSF73-containing
nuclease separate from CFIm. Assume rapid reversible association
represented by a saturating recruitment term with half-effect at 1 U.
Assume both minor RNA cohorts are eligible, pooling 3' processing after
joining, before export. No inference of alternative site identity.

At unit enzyme and CFIm assume 2/T effective cleavage, matching previous
TREX-2 capture and leaving WMM able to compete for unmarked substrate.
Track one downstream RNA fragment per cleavage, with tail synthesis
and all remaining export prerequisites implicit. No poly(A) length
or nucleotide cost inferred. The factor cohort is closed over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_minor_activation as minor, l04_wmm as wmm
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EndProcessing(Component):
    source = "Q16630. Assume a common low-substrate regime for both 3' processing reactions."
    enzyme: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    basal = parameter(1 / (U * T), nonnegative=True)
    extra = parameter(2 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=(basal + extra * factor / (factor + 1 * U)) * enzyme * precursor,
        per_cycle=[spend(1, precursor), form(1, ready), form(1, fragment)], publish_extent=True,
    )


cfim = cell.stock(nucleus, "cpsf6_cfim", U)
enzyme = cell.stock(nucleus, "active_cpsf73_machinery", U)
plain_ready = cell.stock(nucleus, "minor_plain_export_ready", U)
marked_ready = cell.stock(nucleus, "minor_m6a_export_ready", U)
fragment = cell.stock(nucleus, "minor_downstream_fragments", U)
plain = EndProcessing(
    enzyme=enzyme, factor=cfim, precursor=minor.joined, ready=plain_ready, fragment=fragment,
).named("plain_end_processing")
marked = EndProcessing(
    enzyme=enzyme, factor=cfim, precursor=wmm.tagged, ready=marked_ready, fragment=fragment,
).named("marked_end_processing")
parts: tuple[Component, ...] = (
    plain, marked,
    synthesis(enzyme, 0.1 * U / T, source="Assumed delivery and assembly of competent nuclease."),
    degradation(enzyme, 0.1 / T, source="Assumed lifetime tenfold longer than basal processing."),
)
start: dict[Stock, Quantity] = {
    cfim: 1 * U, enzyme: 1 * U, plain_ready: 0 * U, marked_ready: 0 * U, fragment: 0 * U,
}
