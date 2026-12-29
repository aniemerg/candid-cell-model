"""A7MD48, PMCID PMC3321218 and PMC3422667. Neural nSR100
promotes PTBP2 exon 10 inclusion. Skipping permits premature
termination and NMD. Resolve only a supplied responsive neuronal
pulse. Assume a reduced two-way choice after recognition, with
constitutive splicing factors buffered. Treat capture as commitment
and return SRRM4 after processing. Use the same TAP pair for both
isoforms. Lump the first termination event into NMD eligibility.

Compare 0 and 1 U free SRRM4 for newly available PTBP2 and for UPF1
available to other messages. Count one RNA through either splice choice,
including loaded complexes and the cumulative delivery into surveillance.
Include bound in SRRM4 totals and both loaded forms in TAP totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as export, l04_smg1 as nmd, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class NeuralChoice(Component):
    source = "Assume 1 T factor capture at unit SRRM4, 1 T completion and 1 T unassisted skipping."
    precursor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    resolution = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * precursor * factor,
                 per_cycle=[spend(1, factor), move(1, precursor, bound)])
    include = cycle(rate=resolution * bound,
                    per_cycle=[move(1, bound, included), form(1, factor)], publish_extent=True)
    skip = flow(source=precursor, target=skipped, rate=resolution * precursor, publish_total=True)


precursor, factor, bound, included, skipped, intact, short = (
    cell.stock(nucleus, name, U) for name in (
        "ptbp2_premrna", "free_srrm4", "srrm4_ptbp2", "ptbp2_ex10", "ptbp2_skip10",
        "tap_ptbp2_ex10", "tap_ptbp2_skip10",
    )
)
message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("ptbp2_message", "ptbp2_inactive", "ptbp2_ribosomes")
)
ptbp2 = cell.stock(nucleus, "available_ptbp2", U)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("ptbp2_splice_access"),
    NeuralChoice(precursor=precursor, factor=factor, bound=bound, included=included, skipped=skipped),
    export.HostDelivery(nuclear=included, receptor=export.tap.pair, loaded=intact,
                        message=message).named("ptbp2_export"),
    export.HostDelivery(nuclear=skipped, receptor=export.tap.pair, loaded=short,
                        message=nmd.qualifying).named("ptbp2_nmd_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("ptbp2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=ptbp2).named("ptbp2_translation"),
    degradation(ptbp2, 0.05 / T, source="Assume rapid nuclear import and SRSF11-like 20 T life."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, factor, bound, included, skipped, intact, short, message, inactive, engaged, ptbp2)
}
