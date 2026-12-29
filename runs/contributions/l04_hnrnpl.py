"""P14866, PMID 19124611. Human hnRNP L binding promotes inclusion
of its own intron 6 poison exon. Follow a finite precursor pulse.
Unlike PTBP2 the included form goes to surveillance. Reuse equivalent
splicing and receptor transit delays. Assume one effective factor per
responsive RNA, other splice factors sufficient and rapid nuclear return
of new hnRNP L. No translation of a stable product from the poison form.
Pool early termination into arrival in the qualifying NMD cohort.

Compare equal precursor pulses with 0 and 1 U free hnRNP L for UPF1
use and cumulative new protein. Include occupied RNA in regulator
totals and both receptor-bound states in TAP totals. Each precursor
yields only one message across both outcomes.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_srrm4 as neural, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PoisonChoice(neural.NeuralChoice):
    source = "Assume 1 T capture at unit factor and 1 T inclusion or unassisted skipping."


precursor, free, bound, included, skipped, poison_pair, coding_pair = (
    cell.stock(nucleus, name, U) for name in (
        "hnrnpl_precursor", "available_hnrnpl", "hnrnpl_self_bound", "hnrnpl_poison",
        "hnrnpl_coding", "tap_hnrnpl_poison", "tap_hnrnpl_coding",
    )
)
message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hnrnpl_message", "hnrnpl_inactive", "hnrnpl_ribosomes")
)
parts: tuple[Component, ...] = (
    neural.Access(pool=precursor).named("hnrnpl_splice_access"),
    neural.Access(pool=free).named("hnrnpl_free_access"),
    PoisonChoice(precursor=precursor, factor=free, bound=bound, included=included, skipped=skipped),
    neural.export.HostDelivery(nuclear=included, receptor=neural.export.tap.pair, loaded=poison_pair,
                               message=neural.nmd.qualifying).named("hnrnpl_nmd_export"),
    neural.export.HostDelivery(nuclear=skipped, receptor=neural.export.tap.pair, loaded=coding_pair,
                               message=message).named("hnrnpl_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("hnrnpl_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=free).named("hnrnpl_translation"),
    degradation(free, 0.05 / T, source="Borrow PTBP2 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, free, bound, included, skipped, poison_pair, coding_pair, message, inactive, engaged)
}
