"""Trace a hypothetical eligible cohort from minor splicing to translation.

CPX-1605 Description and roster motivate intact nuclear WMM with unresolved
accessory multiplicities. Ke et al. (PMID 28637692) detected early marks on
HeLa nascent RNA. Many half-lives rose at least twofold after Mettl3 loss
in mouse embryonic stem cells. Borrow a twofold hazard contrast only.
Assume one eligible site per background RNA, no minor-intron specificity.
Collapse earlier marking into the interval between joining and export.
Use a closed nuclear donor pulse and one SAM to SAH conversion per mark.

All U and T synthetic. At unit donor and enzyme, marking competes with
1/T export as in transcription. Use effective independent export for this
rare cohort. Assume WMM renewal tenfold slower. Both templates use shared
ribosomes with the same translation defaults. Products count equivalents.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions import l04_minor_activation as minor, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearMark(Component):
    source = "CPX-1605. Competing export and one-way methylation before export."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(joined, capacity=ceiling * joined, grant=proportional)
    write = cycle(
        rate=activity * enzyme * donor * joined,
        per_cycle=[spend(1, donor), form(1, product), spend(1, joined), form(1, tagged)],
        publish_extent=True,
    )
    export = flow(source=joined, target=plain, rate=transport * joined)
    export_marked = flow(source=tagged, target=marked, rate=transport * tagged)


class TemplateLoss(Component):
    source = "PMID 28637692. Lump inactivation and clearance, using the shared baseline."
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    extra = parameter(0.25 / T, nonnegative=True)
    baseline = flow(
        source=plain, target=external("rna_fragments"),
        rate=tr.actb_decay.shortening * plain, publish_total=True,
    )
    accelerated = flow(
        source=marked, target=external("rna_fragments"),
        rate=(tr.actb_decay.shortening + extra) * marked, publish_total=True,
    )


wmm = cell.stock(nucleus, "active_wmm", U)
sam = cell.stock(nucleus, "sam", U)
sah = cell.stock(nucleus, "sah", U)
tagged = cell.stock(nucleus, "minor_joined_m6a", U)
plain = cell.stock(cytosol, "minor_plain", U)
marked = cell.stock(cytosol, "minor_m6a", U)
plain_bound = cell.stock(cytosol, "minor_plain_ribosomes", U)
marked_bound = cell.stock(cytosol, "minor_m6a_ribosomes", U)
plain_output = cell.stock(cytosol, "minor_plain_protein", U)
marked_output = cell.stock(cytosol, "minor_m6a_template_protein", U)
writer = NuclearMark(
    enzyme=wmm, donor=sam, product=sah, joined=minor.joined, tagged=tagged, plain=plain, marked=marked,
)
decay = TemplateLoss(plain=plain, marked=marked)
parts: tuple[Component, ...] = (
    writer, decay,
    synthesis(wmm, 0.1 * U / T, source="Effective production and assembly of nuclear WMM."),
    degradation(wmm, 0.1 / T, source="Synthetic first-order WMM retirement."),
    tr.Translation(message=plain, free=tr.free, engaged=plain_bound, product=plain_output).named("minor_plain"),
    tr.Translation(message=marked, free=tr.free, engaged=marked_bound, product=marked_output).named("minor_m6a"),
)
start: dict[Stock, Quantity] = {
    wmm: 1 * U, sam: 1 * U, sah: 0 * U, tagged: 0 * U, plain: 0 * U, marked: 0 * U,
    plain_bound: 0 * U, marked_bound: 0 * U, plain_output: 0 * U, marked_output: 0 * U,
}
